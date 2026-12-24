"""
Noise that is correlated in time (ADR 0081): a sum of sines and cosines with Gaussian weights beside the white noise of the points, as pulsar timing does it (van Haasteren and Vallisneri 2014,
arXiv:1407.1838). `strength` measures it in what a fit left of a curve, `in_curve` in a curve with a transit, and `Slow` gives the likelihood of residuals with the weights integrated out.
"""
import batman
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import least_squares, minimize

SHORTEST = 20 / 1440            # days: no slow noise faster than this, which is about the ingress of a transit
MODES = 30                      # and no more frequencies than this
FREE = 0.01                     # a hundredth of the flux: far more than what is left of a baseline that was fitted
WORTH = 0.5
STEEPEST = 6.                   # the spectrum falls as j^-g, with g from 0 to this


def waves(time, start=None, span=None):
    '''The sines and cosines of a curve, one column each, of 1 to m cycles in its length (at least one, at most MODES, none faster than SHORTEST), and the number of cycles of each column.'''
    time = np.asarray(time, float)
    start, span = time.min() if start is None else start, np.ptp(time) if span is None else span
    cycles = np.arange(1, int(np.clip(span / SHORTEST, 1, MODES)) + 1)
    angle = 2 * np.pi * np.outer((time - start) / span, cycles)
    return np.hstack([np.sin(angle), np.cos(angle)]), np.r_[cycles, cycles]


class Slow:
    '''
    The slow noise of one curve: its times and the strength found by `strength`, (amplitude, steepness). With `baseline` a level and a quadratic baseline that may be anything within FREE of the flux are
    integrated out as well, for a curve from which a fit has already taken its baseline: held fixed, what the noise and the baseline share would be counted as known.
    '''

    def __init__(self, time, amplitude, steepness, baseline=False):
        self.F, cycles = waves(time)
        self.variance = amplitude ** 2 * cycles ** -float(steepness)
        if baseline:
            time = np.asarray(time, float)
            self.F = np.hstack([self.F, np.vander((time - time.mean()) / np.ptp(time) * 2, 3)])
            self.variance = np.r_[self.variance, 3 * [FREE ** 2]]
        self.on = amplitude > 0
        self._seen = None

    def prepare(self, white):
        '''(the Cholesky factor of S, ln|Phi| + ln|S|) for the variances `white` of the points; the last one is remembered, since a fit without a jitter term asks for it each time.'''
        if self._seen is None or not np.array_equal(self._seen[0], white):
            S = self.F.T @ (self.F / white[:, None])
            S[np.diag_indices_from(S)] += 1 / self.variance
            factor = cho_factor(S, lower=True, check_finite=False)
            self._seen = np.array(white), factor, np.log(self.variance).sum() + 2 * np.log(np.diag(factor[0])).sum()
        return self._seen[1:]

    def extra(self, residuals, white):
        '''What the slow noise adds to -2 ln L of independent points with the variances `white`: a smaller chi-squared, and the price of the covariance.'''
        if not self.on:
            return 0.
        factor, price = self.prepare(white)
        d = self.F.T @ (residuals / white)
        return float(price - d @ cho_solve(factor, d, check_finite=False))


def strength(time, residuals, design, thin=2000):
    '''
    (amplitude, steepness, white scatter) of the noise in `residuals`, what a fit left of a curve: the values that make it most likely with the columns of `design` (the level, the baseline and how the
    transit changes with each of its parameters) integrated out with flat priors, so that what the fit took up of the noise is allowed for. A curve of more than `thin` points is averaged
    first. The amplitude is 0 only if the noise is as likely to be white, within WORTH in ln L: asking for more left the errors too small.
    '''
    time, residuals, design = np.asarray(time, float), np.asarray(residuals, float), np.asarray(design, float)
    n = int(np.ceil(len(time) / thin))
    if n > 1:
        cut = len(time) // n * n
        time, residuals, design = (v[:cut].reshape(-1, n, *v.shape[1:]).mean(axis=1) for v in (time, residuals, design))
    F, cycles = waves(time)
    A = np.linalg.qr(design - 0.)[0]
    FF, Fr, FA, Ar, rr = F.T @ F, F.T @ residuals, F.T @ A, A.T @ residuals, residuals @ residuals
    k, size = A.shape[1], len(time)

    def cost(q):
        white, amplitude, g = np.exp(2 * q[0]), np.exp(2 * q[1]), q[2]
        phi = amplitude * cycles ** -g
        factor = cho_factor(FF / white + np.diag(1 / phi), lower=True)
        half = lambda x, y: -x.T @ cho_solve(factor, y) / white ** 2                                      # the low-rank part of x^T C^-1 y
        AA, Ay, yy = np.eye(k) / white + half(FA, FA), Ar / white + half(FA, Fr), rr / white + half(Fr, Fr)
        inner = cho_factor(AA, lower=True)
        logdet = size * np.log(white) + np.log(phi).sum() + 2 * np.log(np.diag(factor[0])).sum() + 2 * np.log(np.diag(inner[0])).sum()
        return 0.5 * (yy - Ay @ cho_solve(inner, Ay) + logdet)
    left = residuals - A @ Ar
    scatter = np.sqrt(left @ left / (size - k))
    alone = 0.5 * ((size - k) * np.log(scatter ** 2) + (size - k))
    s, best = np.log(scatter), None
    for g in (0.5, 2., 4.):
        for a in (-3., -1.):
            try:
                found = minimize(cost, (s, s + a, g), method='L-BFGS-B', bounds=((s - 4, s + 1), (s - 9, s + 4), (0., STEEPEST)))
            except np.linalg.LinAlgError:
                continue
            if np.isfinite(found.fun) and (best is None or found.fun < best.fun):
                best = found
    if best is None or alone - best.fun < WORTH:
        return 0., 0., float(scatter * np.sqrt(n))
    return float(np.exp(best.x[1])), float(best.x[2]), float(np.exp(best.x[0]) * np.sqrt(n))


def in_curve(time, flux, P, t0, rp, a, b):
    '''
    `strength` of a light curve with a transit, its amplitude and white scatter as a share of the flux: (amplitude, steepness, white scatter). A transit (radius, a/R*, impact parameter, time and two
    limb darkening coefficients, from the values given) and a quadratic baseline are fitted first. `P` and `t0` in days. Points over 5 robust scatters from that fit are left out.
    '''
    time, flux = np.asarray(time, float), np.asarray(flux, float) / np.median(flux)
    x = time - t0 - round((np.median(time) - t0) / P) * P
    base = np.vander((x - x.mean()) / np.ptp(x), 3)
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark = P, 0., 90., 'quadratic'
    reach = 0.1 * np.ptp(x)
    low, high = np.array([0.3 * rp, max(0.4 * a, 1.1), 0., -reach, 0., 0.]), np.array([2. * rp, 2.5 * a, 1., reach, 1., 1.])

    def columns(q):
        p.rp, p.a, late, q1, q2 = q[0], q[1], q[3], q[4], q[5]
        p.t0, p.inc, p.u = late, np.degrees(np.arccos(min(q[2] / q[1], 1.))), [2 * q1 ** 0.5 * q2, q1 ** 0.5 * (1 - 2 * q2)]
        return base * batman.TransitModel(p, x).light_curve(p)[:, None]

    def left(q):
        A = columns(q)
        return flux - A @ np.linalg.lstsq(A, flux, rcond=None)[0]
    quick = np.std(np.diff(flux)) / 2 ** 0.5
    fits = [least_squares(lambda q: left(q) / quick, np.clip([rp, a, start, 0., 0.3, 0.3], low + 1e-9, high - 1e-9), bounds=(low, high), x_scale=(0.01, a / 10, 0.1, 1e-3, 0.1, 0.1), max_nfev=60)
            for start in sorted({min(b, 0.9), 0.2, 0.6})]
    q = min(fits, key=lambda f: f.cost).x
    r = left(q)
    good = np.abs(r - np.median(r)) < 5 * 1.4826 * np.median(np.abs(r - np.median(r)))
    slopes = []
    for step, unit in zip((1e-4, 1e-3 * a, 1e-2, 1e-5, 1e-2, 1e-2), np.eye(6)):
        d = columns(np.clip(q + step * unit, low, high))[:, 2] - columns(np.clip(q - step * unit, low, high))[:, 2]
        slopes.append(d / (np.abs(d).max() or 1.))
    return strength(time[good], r[good], np.column_stack([columns(q), *slopes])[good])
