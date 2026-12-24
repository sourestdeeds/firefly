"""
ADR 0081, criteria 2 to 5: how often the 68% interval holds the truth, with independent points and with the slow noise of firefly/analysis/noise.py.

    python -I coverage.py <simulated|real|white> <folder of residuals> <out.csv> <first> <last>

Each trial puts a random transit on noise with the times of a real JWST curve: `simulated` slow and white noise, the `real` residuals shifted round and turned over at random, or `white` noise. It is
fitted by nested sampling in (Rp/R*, a/R*, b, mid-time, q1, q2), the level and the quadratic baseline integrated out in both ways.
"""
import glob
import os
import sys
from pathlib import Path

import batman
import dynesty
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.noise import strength, waves  # noqa: E402

NAMES = 'k', 'a', 'b', 'late', 'q1', 'q2'


def transit(q, x, P):
    k, a, b, late, q1, q2 = q
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.ecc, p.w, p.limb_dark = late, P, k, a, 0., 90., 'quadratic'
    p.inc, p.u = np.degrees(np.arccos(min(b / a, 1.))), [2 * q1 ** .5 * q2, q1 ** .5 * (1 - 2 * q2)]
    return batman.TransitModel(p, x).light_curve(p)


class Fit:
    def __init__(self, x, y, P, truth, width):
        self.x, self.y, self.P = x, y, P
        self.base = np.vander(x / np.abs(x).max(), 3)
        k, a = truth[:2]
        self.low = np.array([0.5 * k, 0.5 * a, 0., -width, 0., 0.])
        self.high = np.array([1.5 * k, 1.5 * a, 1., width, 1., 1.])
        noise = np.std(np.diff(y)) / 2 ** .5
        self.best = min((least_squares(lambda q: self.left(q) / noise, np.clip([k, a, b, 0., .3, .3], self.low + 1e-9, self.high - 1e-9), bounds=(self.low, self.high), x_scale=(.01, 1., .1, 1e-3, .1, .1), max_nfev=80) for b in (.1, .4, .7)), key=lambda r: r.cost).x

    def columns(self, q):
        m = transit(q, self.x, self.P)
        return np.column_stack([m, self.base[:, 0] * m, self.base[:, 1] * m])

    def left(self, q):
        A = self.columns(q)
        return self.y - A @ np.linalg.lstsq(A, self.y, rcond=None)[0]

    def noise(self):
        '''(amplitude, steepness, white) with the first-order changes of the transit integrated out.'''
        steps = np.array([1e-4, 1e-2, 1e-2, 1e-5, 1e-2, 1e-2])
        m = lambda q: transit(np.clip(q, self.low, self.high), self.x, self.P)  # noqa: E731
        grads = [m(self.best + s * e) - m(self.best - s * e) for s, e in zip(steps, np.eye(6))]
        D = np.column_stack([self.columns(self.best)] + [g / (np.abs(g).max() + 1e-30) for g in grads])
        return strength(self.x, self.left(self.best), D)

    def run(self, amplitude, steepness, white, seed):
        F, cycles = waves(self.x)
        if amplitude > 0:
            S = cho_factor(F.T @ F / white ** 2 + np.diag(cycles ** steepness / amplitude ** 2), lower=True)
            inverse = lambda v: v / white ** 2 - F @ cho_solve(S, F.T @ v) / white ** 4  # noqa: E731
        else:
            inverse = lambda v: v / white ** 2  # noqa: E731
        Cy = inverse(self.y)
        yy = self.y @ Cy

        def lnl(q):
            A = self.columns(q)
            N, b = A.T @ inverse(A), A.T @ Cy
            try:
                L = cho_factor(N, lower=True)
            except np.linalg.LinAlgError:
                return -1e300
            return -0.5 * (yy - b @ cho_solve(L, b)) - np.log(np.diag(L[0])).sum()
        sampler = dynesty.NestedSampler(lnl, lambda u: self.low + u * (self.high - self.low), 6, nlive=250, sample='rslice', rstate=np.random.default_rng(seed))
        sampler.run_nested(print_progress=False, dlogz=0.2)
        res = sampler.results
        w = np.exp(res.logwt - res.logz[-1])
        out = []
        for i in range(6):
            o = np.argsort(res.samples[:, i])
            out.append(np.interp((.16, .5, .84), np.cumsum(w[o]) / w.sum(), res.samples[o, i]))
        return out


def trial(kind, path, i):
    rng = np.random.default_rng(1000 + i)
    d = pd.read_csv(path)
    t, r = d.Time.to_numpy(float), d.Residual.to_numpy(float)
    n = int(np.ceil(len(t) / 1000))                              # averages, so that a trial takes seconds
    cut = len(t) // n * n
    t, r = t[:cut].reshape(-1, n).mean(1), r[:cut].reshape(-1, n).mean(1)
    keep = np.abs(r - np.median(r)) < 5 * 1.4826 * np.median(np.abs(r - np.median(r)))        # ADR 0080 is another matter
    t, r = t[keep], r[keep]
    span, white = np.ptp(t), np.std(np.diff(r)) / 2 ** .5
    x = t - t.mean()
    lasts = rng.uniform(.25, .4) * span                          # the transit takes a quarter to two fifths of the curve, somewhere near the middle
    k, a, b, late = rng.uniform(.05, .15), rng.uniform(6, 20), rng.uniform(0, .7), rng.uniform(-.08, .08) * span
    P = lasts * np.pi * a / ((1 + k) ** 2 - b ** 2) ** .5
    truth = np.array([k, a, b, late, .25, .35])
    if kind == 'real':
        noise = np.roll(r, rng.integers(len(r))) * rng.choice([-1, 1])
        amplitude = steepness = np.nan
    else:
        noise = rng.normal(0, white, len(t))
        amplitude, steepness = (white * np.exp(rng.uniform(np.log(.1), np.log(1.))), rng.uniform(0.5, 3.)) if kind == 'simulated' else (0., 0.)
        if amplitude:
            F, cycles = waves(x)
            noise = noise + F @ (rng.normal(size=len(cycles)) * amplitude * cycles ** (-steepness / 2))
    y = transit(truth, x, P) * (1 + rng.normal(0, 1e-3) * x / span) + noise
    fit = Fit(x, y, P, truth, .15 * span)
    A, g, s = fit.noise()
    out = dict(trial=i, curve=Path(path).stem, points=len(t), white=white, put_A=amplitude, put_g=steepness, A=A, g=g, s=s)
    scatter = np.std(fit.left(fit.best)) * (len(t) / (len(t) - 9)) ** .5
    for arm, setting in (('white', (0., 0., scatter)), ('slow', (A, g, s))):
        if arm == 'slow' and A == 0:
            found = previous
        else:
            found = fit.run(*setting, seed=i)
        previous = found
        for name, true, (lo, mid, hi) in zip(NAMES, truth, found):
            out.update({f'{arm}_{name}_in': lo <= true <= hi, f'{arm}_{name}_z': (mid - true) / ((hi - lo) / 2), f'{arm}_{name}_err': (hi - lo) / 2})
    return out


if __name__ == '__main__':
    kind, folder, out, first, last = sys.argv[1:]
    curves = [p for p in sorted(glob.glob(os.path.join(os.path.expanduser(folder), '*.csv'))) if 'jw01366' not in p]
    order = np.random.default_rng(5).permutation(len(curves))
    rows = []
    for i in range(int(first), int(last)):
        rows.append(trial(kind, curves[order[i % len(curves)]], i))
        pd.DataFrame(rows).to_csv(os.path.expanduser(out), index=False)
        print(i, rows[-1]['curve'][:40], 'A/white %.2f g %.1f' % (rows[-1]['A'] / rows[-1]['s'], rows[-1]['g']), {a: '%.2f' % rows[-1][f'{a}_k_z'] for a in ('white', 'slow')}, flush=True)
