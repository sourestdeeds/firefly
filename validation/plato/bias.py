"""
ADR 0059, the second part: why are the radii of arm B off? Least squares on the curves of the runs, with no sampler and no TransitFit.

    python -I bias.py ld      <oxford folder> <store> <work>       # the catalogue's limb darkening of the eight stars (needs pyarrow), work/ld.json
    python -I bias.py ldprior <runs> <work>                        # LDTk's prior as each run had it, work/ldprior.json (work/ldtk/<n>: a copy of the run's LDTk files)
    python -I bias.py study   <store> <runs> <work> [planets]      # the fits, work/study.json (about an hour)
    python -I bias.py best    <store> <runs> <work> [planets]      # what reporting the most likely sample does, work/best.json (about 20 minutes)
    python -I bias.py read    <store> <runs> <work>                 # the tables

The model is TransitFit's: a quadratic per curve, P and t0 fixed, a circular orbit, Rp/R*, a/R* (prior 20%), b and the two coefficients of the quadratic law under LDTk's
prior. The baseline is removed by projection (it is linear), so a fit has five parameters. `VARIANTS` change one thing at a time.
"""
import csv
import glob
import io
import json
import math
import os
import sys
import zipfile

import numpy as np

EXPOSURE = 600 / 86400
STEP = 0.25 / 1440            # days between the points the model is computed at; it is interpolated, and integrated for the smearing
MAX_PHASES = 50
SAMPLES = 10000             # about the number a folded fit of the runs took (9,781 iterations in B0)
GRID = np.linspace(0, 0.95, 20)         # the impact parameters a posterior is added up over
# name: (smear, law, multiplier of LDTk's errors, order of the baseline, a/R* prior: 'wide' 20%, 'star' 5% round the truth's density,
# 'none' for the highest likelihood, which is what TransitFit reports as its best value)
VARIANTS = {
    'run': (False, 'quadratic', 1., 2, 'wide'), 'smear': (True, 'quadratic', 1., 2, 'wide'), 'ld10': (False, 'quadratic', 10., 2, 'wide'),
    'smear+ld10': (True, 'quadratic', 10., 2, 'wide'), 'true ld': (False, 'truth', 1., 2, 'wide'), 'smear+true ld': (True, 'truth', 1., 2, 'wide'),
    'run, linear': (False, 'quadratic', 1., 1, 'wide'), 'run, level only': (False, 'quadratic', 1., 0, 'wide'),
    'all true, linear': (True, 'truth', 1., 1, 'wide'), 'all true, level only': (True, 'truth', 1., 0, 'wide'),
    'run, best': (False, 'quadratic', 1., 2, 'none'), 'smear, best': (True, 'quadratic', 1., 2, 'none'),
    'run+star': (False, 'quadratic', 1., 2, 'star'), 'smear+star': (True, 'quadratic', 1., 2, 'star'), 'smear+ld10+star': (True, 'quadratic', 10., 2, 'star'),
}
MOCKED = ('run', 'smear', 'smear+ld10', 'smear+star')     # the variants whose posterior is found at the other phases, with the two 'best' ones


def ld(source, store, work):
    import pandas as pd
    p = pd.read_feather(os.path.join(source, 'planet_catalog_inner.ftr')).set_index('PICid')
    out = {i: [float(p.loc[json.load(open(f'{store}/{i}.json'))['picid'], f'LD_a{j}']) for j in (1, 2, 3, 4)] for i in range(8)}
    json.dump(out, open(f'{work}/ld.json', 'w'))


def ldprior(runs, work):
    '''LDTk's reduced-rank likelihood is a Gaussian in the few leading modes of its profiles, so for a law linear in u it is |R u - c|^2 / multiplier^2.'''
    from ldtk import BoxcarFilter, LDPSetCreator
    np.random.seed(1)
    laws, out = json.load(open(f'{work}/ld.json')), {}
    for i in range(8):
        host = {}
        for line in open(f'{runs}/B{i}/log.txt'):
            if line.startswith('| host_'):
                f = [v.strip() for v in line.split('|')]
                host[f[1]] = float(f[3]), float(f[4])
        profiles = LDPSetCreator(teff=host['host_T'], logg=host['host_logg'], z=host['host_z'], filters=[BoxcarFilter(0, 500, 1000)], cache=f'{work}/ldtk/{i}', dataset='visir-lowres').create_profiles(nsamples=20000)
        like, mu = profiles._rrll[0], profiles._mu
        modes = like.eigenvectors / np.sqrt(like.eigenvalues)
        R, c = modes.T @ np.vstack([mu - 1, -(1 - mu) ** 2]).T, modes.T @ (like.mean - 1)
        m, a = np.linspace(0.02, 1, 200), laws[str(i)]
        intensity, w = 1 - sum(a[j] * (1 - m ** ((j + 1) / 2)) for j in range(4)), np.sqrt(m)
        truth = np.linalg.lstsq(np.vstack([m - 1, -(1 - m) ** 2]).T * w[:, None], (intensity - 1) * w, rcond=None)[0]
        out[i] = dict(R=R.tolist(), c=c.tolist(), u=np.linalg.lstsq(R, c, rcond=None)[0].tolist(), su=np.sqrt(np.diag(np.linalg.pinv(R.T @ R))).tolist(), modes=int(like.nk),
                      truth=truth.tolist(), penalty=float(np.sum((R @ truth - c) ** 2)))
    json.dump(out, open(f'{work}/ldprior.json', 'w'))


def shape(dt, P, k, a, b, law, coefficients, smear):
    '''The transit at the times `dt` from its middle, instantaneous or averaged over the exposure.'''
    import batman
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, k, a, math.degrees(math.acos(min(b / a, 1.))), 0., 90., list(coefficients), law
    chord = (1 + k) ** 2 - b ** 2
    half = P / math.pi * math.asin(min(math.sqrt(max(chord, 1e-6)) / a, 1.)) / 2 * 1.02 + EXPOSURE
    grid = np.arange(0., half + 3 * STEP, STEP)
    dip = 1 - batman.TransitModel(p, grid, max_err=1. if law == 'quadratic' else 0.3).light_curve(p)
    x = np.abs(dt)
    if not smear:
        return 1 - np.interp(x, grid, dip, right=0.)
    area = np.concatenate([[0.], np.cumsum((dip[1:] + dip[:-1]) / 2) * STEP])
    integral = lambda t: np.sign(t) * np.interp(np.abs(t), grid, area)
    return 1 - (integral(x + EXPOSURE / 2) - integral(x - EXPOSURE / 2)) / EXPOSURE


class Curves:
    '''The windows round the transits: time from mid-transit, flux, error and the curve each point belongs to; `project` takes a polynomial per curve out.'''

    def __init__(self, time, flux, error, centres, half, t14, most=None):
        parts = []
        for c in centres:
            lo, hi = np.searchsorted(time, (c - half, c + half))
            dt = time[lo:hi] - c
            if (np.abs(dt) < t14).sum() < 0.9 * 2 * t14 / EXPOSURE or len(dt) < 0.6 * 2 * half / EXPOSURE:
                continue
            parts.append((dt, flux[lo:hi] / np.median(flux[lo:hi]), error[lo:hi]))
            if most and len(parts) == most:
                break
        self.n = len(parts)
        self.dt, self.flux, self.error = (np.concatenate([p[j] for p in parts]) for j in range(3))
        self.ends = np.cumsum([0] + [len(p[0]) for p in parts])
        self.half, self.t14, self.bases = half, t14, {}

    def project(self, values, order):
        if order not in self.bases:
            self.bases[order] = [np.linalg.qr(np.vander(self.dt[i:j] / self.half, order + 1))[0] for i, j in zip(self.ends[:-1], self.ends[1:])]
        out = values.copy()
        for q, i, j in zip(self.bases[order], self.ends[:-1], self.ends[1:]):
            out[i:j] -= q @ (q.T @ values[i:j])
        return out

    def scatter(self, model, order=2):
        '''The scatter per point after the model and the baseline, which is what the fitted jitter term gives; never under the stated error.'''
        r = self.project(self.flux - model, order)
        return max(float(np.median(self.error)), math.sqrt(float(np.sum(r ** 2)) / (len(r) - (order + 1) * self.n)))


def fit(curves, truth, prior, law, variant, sigma=None, starts=(0.1, 0.5, 0.75), marginal=False, sampler=None):
    '''
    The best of the least-squares fits from a few impact parameters: dict of k, a (from the truth, as a fraction), b, u, chi2 and the error of k from the curvature.
    `marginal`: the posterior instead, from a fit at every impact parameter of GRID, each a Gaussian in the other parameters (Laplace), added up with the prior of the runs,
    which is uniform in the inclination and in Rp/R*: the median, the 16th and 84th percentiles and the standard deviation of k, and the same of b.
    `sampler`, a random generator: also `best`, Rp/R* of the most likely of SAMPLES draws from that posterior, the prior on a/R* left out of the likelihood, as TransitFit's best value is.
    '''
    from scipy.optimize import least_squares
    smear, kind, multiplier, order, width = VARIANTS[variant]
    P, free = truth['P'], kind == 'quadratic'
    if sigma is None:
        sigma = curves.scatter(shape(curves.dt, P, truth['k'], truth['a'], truth['b'], 'nonlinear', law, True), order)
    a0, da = {'wide': (truth['prior']['a'], 0.2 * truth['prior']['a']), 'star': (truth['a'], 0.05 * truth['a']), 'none': (truth['a'], 1e6)}[width]
    R, c = np.array(prior['R']) / multiplier, np.array(prior['c']) / multiplier
    data = curves.project(curves.flux, order)

    def residual(x):
        k, a, b = x[0] * truth['k'], x[1] * truth['a'], x[2]
        m = shape(curves.dt, P, k, a, b, 'quadratic' if free else 'nonlinear', x[3:] if free else law, smear)
        r = [(data - curves.project(m, order)) / sigma, [(a - a0) / da]]
        return np.concatenate(r + ([R @ x[3:] - c] if free else []))
    if marginal:
        x, parts = [1., 1.] + (list(prior['u']) if free else []), []
        whole = []
        for b in GRID:
            x[1] = min(max(math.sqrt((1 - b ** 2) / (1 - truth['b'] ** 2)), 0.25), 2.9) if not parts else x[1]
            s = least_squares(lambda y: residual(np.concatenate([y[:2], [b], y[2:]])), x, bounds=([0.3, 0.2] + [0., -0.5] * free, [3., 3.] + [1.2, 1.] * free), diff_step=1e-4,
                              x_scale=[0.01, 0.05] + [0.03, 0.03] * free, max_nfev=40)
            x, covariance = list(s.x), np.linalg.pinv(s.jac.T @ s.jac)
            parts.append((-s.cost + 0.5 * np.linalg.slogdet(covariance)[1] - math.log(s.x[1]), s.x[0] - 1, math.sqrt(covariance[0, 0])))
            whole.append(np.concatenate([[s.cost], s.x, covariance.ravel()]))
        logw, mean, error = np.array(parts).T
        fine = np.linspace(GRID[0], GRID[-1], 400)
        logw, mean, error = (np.interp(fine, GRID, v) for v in (logw, mean, error))
        w = np.exp(logw - logw.max())
        w /= w.sum()
        from scipy.stats import norm
        at = np.linspace((mean - 5 * error).min(), (mean + 5 * error).max(), 3000)
        below = sum(wi * norm.cdf(at, m, e) for wi, m, e in zip(w, mean, error) if wi > 1e-5) / w[w > 1e-5].sum()
        middle = float(w @ mean)
        extra = {}
        if sampler is not None:
            from scipy.interpolate import CubicSpline, make_interp_spline
            at_b, n = sampler.choice(fine, SAMPLES, p=w), len(x)
            rows, covariances = CubicSpline(GRID, whole)(at_b), make_interp_spline(GRID, whole, k=1)(at_b)[:, n + 1:].reshape(-1, n, n)      # linear, so that they stay covariances
            z = sampler.normal(size=(SAMPLES, n))
            values = rows[:, 1:n + 1] + np.einsum('ijk,ik->ij', np.linalg.cholesky(covariances + 1e-14 * np.eye(n)), z)
            likelihood = -rows[:, 0] - 0.5 * (z ** 2).sum(1) + 0.5 * ((values[:, 1] * truth['a'] - a0) / da) ** 2
            extra['best'] = float(values[np.argmax(likelihood), 0] - 1)
        return dict(**extra, k=float(np.interp(0.5, below, at)), low=float(np.interp(0.1587, below, at)), high=float(np.interp(0.8413, below, at)), dk=math.sqrt(float(w @ (error ** 2 + (mean - middle) ** 2))),
                    b=float(np.interp(0.5, np.cumsum(w), fine)), b_low=float(np.interp(0.1587, np.cumsum(w), fine)), b_high=float(np.interp(0.8413, np.cumsum(w), fine)))
    best = None
    for b in starts:
        x0 = [1., math.sqrt(max((1 - b ** 2) / (1 - truth['b'] ** 2), 0.05)), b] + (list(prior['u']) if free else [])
        lower, upper = [0.3, 0.2, 0.] + [0., -0.5] * free, [3., 3., 1.] + [1.2, 1.] * free
        s = least_squares(residual, x0, bounds=(lower, upper), diff_step=1e-4, x_scale=[0.01, 0.05, 0.1] + [0.03, 0.03] * free, max_nfev=60)
        if best is None or s.cost < best.cost:
            best = s
    covariance = np.linalg.pinv(best.jac.T @ best.jac)
    return dict(k=best.x[0] - 1, a=best.x[1] - 1, b=best.x[2], u=[float(v) for v in best.x[3:]], chi2=2 * best.cost, dk=math.sqrt(covariance[0, 0]), sigma=sigma)


def beta(position, residual, width):
    '''The scatter of means over `width` against that of white noise, as `red_noise_beta` in firefly/utils/binning.py with equal errors (full bins only).'''
    index = np.floor((position - position.min()) / width).astype(int)
    n = np.bincount(index)
    mean = np.bincount(index, weights=residual)[n > 0.5 * n.max()] / n[n > 0.5 * n.max()]
    n = n[n > 0.5 * n.max()]
    return float(np.std(mean) / (np.std(residual) * np.sqrt(np.mean(1 / n))) * math.sqrt(len(mean) / (len(mean) - 1)))


def saved(runs, i):
    '''What run B<i> gave, the ephemeris it folded with, the half width of its windows, and its own detrended curves.'''
    with zipfile.ZipFile(glob.glob(f'{runs}/B{i}/firefly/*.zip')[-1]) as z:
        table = lambda n: list(csv.DictReader(io.StringIO(z.read(n).decode())))
        rows = {r['Parameter']: (float(r['Best']), float(r['Error']) if r['Error'] not in ('-', '') else math.nan) for r in table([n for n in z.namelist() if n.endswith('output_parameters/summary_output.csv')][0])}
        P, t0 = rows['P'][0], rows['t0'][0]
        folded = []
        for n in sorted(n for n in z.namelist() if n.endswith('_detrended.csv')):
            folded += [(float(r['Time']), float(r['Normalised flux']), float(r['Flux uncertainty'])) for r in table(n)]
        time, flux, error = np.array(folded).T
    dt = (time - t0 + P / 2) % P - P / 2
    return rows, P, t0, float(np.abs(dt).max()), dt, flux, error


def study(store, runs, work, planets='01234567'):
    out = json.load(open(f'{work}/study.json')) if os.path.exists(f'{work}/study.json') else {}
    laws, priors = json.load(open(f'{work}/ld.json')), json.load(open(f'{work}/ldprior.json'))
    for i in planets:
        truth, law, prior = json.load(open(f'{store}/{i}.json')), laws[i], priors[i]
        rows, P, t0, half, dt, flux, error = saved(runs, i)
        time, curve, err = np.loadtxt(f'{store}/{i}.csv', delimiter=',', skiprows=1).T
        true_shape = lambda x, b=truth['b']: shape(x, truth['P'], truth['k'], truth['a'] * math.sqrt((1 - b ** 2) / (1 - truth['b'] ** 2)), b, 'nonlinear', law, True)
        epochs = np.arange(-1, int(740 / truth['P']) + 2)
        real = Curves(time, curve, err, t0 + (epochs + round((truth['t0'] - t0) / P)) * P, half, truth['t14'])
        r = out[i] = dict(run=dict(k=rows['rp/r*'][0] / truth['k'] - 1, dk=rows['rp/r*'][1] / truth['k'], a=rows['a/r*'][0] / truth['a'] - 1, b=rows['a/r*'][0] * math.cos(math.radians(rows['inc'][0]))),
                          truth_b=truth['b'], curves=real.n, half=half, ingress=truth['k'] * truth['P'] / math.pi / truth['a'] / math.sqrt(1 - truth['b'] ** 2) * 1440)
        # the run's own detrended curves: its second stage, with the baseline held
        order = np.argsort(dt)
        own = Curves(dt[order], flux[order], np.full(len(dt), np.median(error)), [0.], half * 1.01, truth['t14'])
        own.flux, own.project = flux[order], lambda v, _: v
        r['own'] = fit(own, truth, prior, law, 'run', sigma=max(float(np.median(error)), float(np.std(flux - true_shape(dt)))))
        for name in ('run, best', 'smear', 'smear, best'):
            r['own ' + name] = fit(own, truth, prior, law, name, sigma=r['own']['sigma'])
        r['own posterior'] = {v: fit(own, truth, prior, law, v, sigma=r['own']['sigma'], marginal=True) for v in MOCKED}
        sigma = real.scatter(true_shape(real.dt))
        r['real'] = {v: fit(real, truth, prior, law, v, sigma=None if v.endswith(('linear', 'level only')) else sigma) for v in VARIANTS}
        r['posterior'] = {v: fit(real, truth, prior, law, v, sigma=sigma, marginal=True) for v in MOCKED}
        # no noise at all: what the model alone does
        clean = Curves(time, curve, err, t0 + (epochs + round((truth['t0'] - t0) / P)) * P, half, truth['t14'])
        clean.flux = true_shape(clean.dt)
        r['clean'] = {v: fit(clean, truth, prior, law, v, sigma=sigma) for v in VARIANTS}
        r['clean posterior'] = {v: fit(clean, truth, prior, law, v, sigma=sigma, marginal=True) for v in MOCKED}
        # the same transit at other times of the same star, and in white noise of the same size
        free = curve / true_shape((time - truth['t0'] + truth['P'] / 2) % truth['P'] - truth['P'] / 2)
        count = min(MAX_PHASES, int(truth['P'] / truth['t14']) - 2)
        shifts, rng = (np.arange(count) + 1) / (count + 1) * truth['P'], np.random.default_rng(int(i))
        q = real.project(1 - true_shape(real.dt), 2)
        r['amplitude here'] = float(q @ (true_shape(real.dt) - real.flux) / (q @ q))       # the depth the star's own noise adds at the real transits, of the depth
        r['star'], r['white'], r['white b=0.5'], amplitude, short = [], [], [], {'star': [], 'white': [], 'star, linear': [], 'star, level only': []}, []
        for s in shifts:
            c = Curves(time, free, err, truth['t0'] + s + epochs * truth['P'], half, truth['t14'], most=real.n)
            if c.n < real.n - 1:
                continue
            noise, dip = c.flux - 1, 1 - true_shape(c.dt)
            size = c.scatter(np.ones(len(c.dt)))
            white = rng.normal(0, size, len(c.dt))
            q = c.project(dip, 2)
            for name, n in (('star', noise), ('white', white)):
                amplitude[name].append(float(-q @ n / (q @ q)))
            for name, order in (('star, linear', 1), ('star, level only', 0)):
                q = c.project(dip, order)
                amplitude[name].append(float(-q @ noise / (q @ q)))
            rest = c.project(noise, 2)
            curve_of = np.repeat(np.arange(c.n), np.diff(c.ends))
            in_time = c.dt + curve_of * 10 * half
            short.append([beta(c.dt, rest, 10 / 1440), beta(in_time, rest, r['ingress'] / 1440 if r['ingress'] > 20 else 20 / 1440), beta(in_time, rest, 1 / 24), beta(in_time, rest, truth['t14']), beta(c.dt, rest, truth['t14'])])
            for name, n, b in (('star', noise, truth['b']), ('white', white, truth['b']), ('white b=0.5', white, 0.5)):
                c.flux = true_shape(c.dt, b) + n
                here = {**truth, 'b': b, 'a': truth['a'] * math.sqrt((1 - b ** 2) / (1 - truth['b'] ** 2))} if b != truth['b'] else truth       # same duration, so a prior round its own a/R*
                here = {**here, 'prior': {**truth['prior'], 'a': truth['prior']['a'] * here['a'] / truth['a']}}
                found = {v: fit(c, here, prior, law, v, sigma=size, marginal=True) for v in (MOCKED if b == truth['b'] else ('smear',))}
                found.update({v: fit(c, here, prior, law, v, sigma=size) for v in (('run, best', 'smear, best') if b == truth['b'] else ('smear, best',))})
                r[name].append(found)
        r['amplitude'] = amplitude
        r['beta'] = np.median(short, axis=0).tolist()
        json.dump(out, open(f'{work}/study.json', 'w'))
        print(f"B{i} done: run {r['run']['k']:+.1%}, own curves {r['own']['k']:+.1%}, joint {r['real']['run']['k']:+.1%}, clean {r['clean']['run']['k']:+.1%}, {len(r['star'])} phases", flush=True)


def best(store, runs, work, planets='01234567', redraws=100):
    '''What the choice of the best sample does: the most likely of SAMPLES draws against the median, for the curves each run folded (many times) and at the other phases of the star.'''
    laws, priors, out = json.load(open(f'{work}/ld.json')), json.load(open(f'{work}/ldprior.json')), {}
    for i in planets:
        truth, law, prior, rng = json.load(open(f'{store}/{i}.json')), laws[i], priors[i], np.random.default_rng(100 + int(i))
        rows, P, t0, half, dt, flux, error = saved(runs, i)
        model = lambda x: shape(x, truth['P'], truth['k'], truth['a'], truth['b'], 'nonlinear', law, True)
        order = np.argsort(dt)
        own = Curves(dt[order], flux[order], np.full(len(dt), np.median(error)), [0.], half * 1.01, truth['t14'])
        own.flux, own.project = flux[order], lambda v, _: v
        sigma = max(float(np.median(error)), float(np.std(flux - model(dt))))
        folded = [fit(own, truth, prior, law, 'run', sigma=sigma, marginal=True, sampler=rng)['best'] for _ in range(redraws)]
        time, curve, err = np.loadtxt(f'{store}/{i}.csv', delimiter=',', skiprows=1).T
        epochs, count = np.arange(-1, int(740 / truth['P']) + 2), min(MAX_PHASES, int(truth['P'] / truth['t14']) - 2)
        free = curve / model((time - truth['t0'] + truth['P'] / 2) % truth['P'] - truth['P'] / 2)
        phases = []
        for s in (np.arange(count) + 1) / (count + 1) * truth['P']:
            c = Curves(time, free, err, truth['t0'] + s + epochs * truth['P'], half, truth['t14'], most=json.load(open(f'{work}/study.json'))[i]['curves'])
            if c.n < json.load(open(f'{work}/study.json'))[i]['curves'] - 1:
                continue
            size = c.scatter(np.ones(len(c.dt)))
            c.flux = model(c.dt) + c.flux - 1
            f = {v: fit(c, truth, prior, law, v, sigma=size, marginal=True, sampler=rng) for v in ('run', 'smear')}
            phases.append({v: [q['best'], q['k'], q['dk']] for v, q in f.items()})
        out[i] = dict(folded=folded, phases=phases)
        json.dump(out, open(f'{work}/best.json', 'w'))
        print('B' + i, 'done', flush=True)


def likelihood(store, runs, work):
    '''-2 ln L of the curves each run folded (LDTk's prior in it, the prior on a/R* not) at the reported values, at the least-squares fit and at the truth, above its smallest value.'''
    from scipy.optimize import least_squares
    priors, found = json.load(open(f'{work}/ldprior.json')), json.load(open(f'{work}/study.json'))
    print('\n-2 ln L of the folded curves above its smallest value: at what the run reported, at the least-squares fit under the prior on a/R*, and at the true shape as an instant and smeared.')
    for i, r in found.items():
        truth, (rows, P, _, _, dt, flux, _) = json.load(open(f'{store}/{i}.json')), saved(runs, i)
        R, c, sigma = np.array(priors[i]['R']), np.array(priors[i]['c']), r['own']['sigma']

        def residual(u, k, a, b, smear=False):
            return np.concatenate([(flux - shape(dt, truth['P'], k, a, b, 'quadratic', u, smear)) / sigma, R @ u - c])
        at = lambda f: float(np.sum(residual(np.array(f['u']), (1 + f['k']) * truth['k'], (1 + f['a']) * truth['a'], f['b']) ** 2))
        a, inc = rows['a/r*'][0], rows['inc'][0]
        lowest = at(r['own run, best'])
        values = [float(np.sum(residual(np.array([rows['u0'][0], rows['u1'][0]]), rows['rp/r*'][0], a, a * math.cos(math.radians(inc))) ** 2)), at(r['own'])]
        values += [2 * least_squares(residual, priors[i]['u'], args=(truth['k'], truth['a'], truth['b'], smear)).cost for smear in (False, True)]
        print(f'  B{i} reported {values[0] - lowest:.1f}, least squares {values[1] - lowest:.1f}, truth as an instant {values[2] - lowest:.1f}, smeared {values[3] - lowest:.1f}')


def read(store, runs, work):
    out = json.load(open(f'{work}/study.json'))
    pc = lambda v: f'{100 * v:+5.1f}'
    print('Rp/R* in % from the truth, and b. `run`: what the run gave. `folded`: the same model on the detrended curves the run folded; `joint`: baselines fitted with the transit.')
    print('MAP: the least-squares fit; best: the highest likelihood without the prior on a/R*, which is what TransitFit reports (the best sample); post.: the posterior median, its standard deviation')
    print('      true b  ingress |  run          b    | folded: best   b     MAP    post.  +-     b    | joint: post. +-     b   (min, b_low to b_high)')
    for i, r in out.items():
        a, p, q = r['own run, best'], r['own posterior']['run'], r['posterior']['run']
        print(f"  B{i}   {r['truth_b']:.2f}   {r['ingress']:4.1f}   | {pc(r['run']['k'])} +-{100 * r['run']['dk']:.1f}  {r['run']['b']:.2f} | {pc(a['k'])}        {a['b']:.2f}  {pc(r['own']['k'])}  {pc(p['k'])}  {100 * p['dk']:.1f}  {p['b']:.2f}  | {pc(q['k'])}  {100 * q['dk']:.1f}  {q['b']:.2f}  ({q['b_low']:.2f} to {q['b_high']:.2f})")
    print('\nWhere the distance of the reported Rp/R* comes from, in points of %. sample: the reported value less the posterior median of the same folded curves; held: folded less joint; smearing: joint, instant less')
    print('smeared; b near 0: the smeared posterior median of the truth without noise (b cannot be negative, and its prior is flat); noise: what is left.')
    for i, r in out.items():
        a, b, c, d, e = r['run']['k'], r['own posterior']['run']['k'], r['posterior']['run']['k'], r['posterior']['smear']['k'], r['clean posterior']['smear']['k']
        print(f'  B{i} {pc(a)} = sample {pc(a - b)}, held {pc(b - c)}, smearing {pc(c - d)}, b near 0 {pc(e)}, noise {pc(d - e)}')
    size = lambda f: 100 * np.median([abs(f(r)) for r in out.values()])
    print(f"  median distance: reported {size(lambda r: r['run']['k']):.1f}%, posterior median {size(lambda r: r['own posterior']['run']['k']):.1f}% (folded), smeared {size(lambda r: r['posterior']['smear']['k']):.1f}% (joint), "
          f"smeared with a/R* from the star {size(lambda r: r['posterior']['smear+star']['k']):.1f}%; the highest likelihood, smeared {size(lambda r: r['real']['smear, best']['k']):.1f}%")
    for name, what in (('clean', 'No noise: the truth itself fitted with each model (MAP; Rp/R* in %, b)'), ('real', 'The curves of the runs (MAP; Rp/R* in %, b)')):
        print(f'\n{what}\n' + ' ' * 24 + ''.join(f'   B{i}        ' for i in out))
        for v in VARIANTS:
            print(f'  {v:22s}' + ''.join(f" {pc(r[name][v]['k'])} {r[name][v]['b']:.2f}  " for r in out.values()))
    for name, what in (('clean posterior', 'No noise: the posterior median'), ('posterior', 'The curves of the runs: the posterior median and its standard deviation')):
        print(f'\n{what} (Rp/R* in %, b)\n' + ' ' * 24 + ''.join(f'   B{i}             ' for i in out))
        for v in MOCKED:
            print(f'  {v:22s}' + ''.join(f" {pc(r[name][v]['k'])} +-{100 * r[name][v]['dk']:.1f}  {r[name][v]['b']:.2f}  " for r in out.values()))
    print('\nThe same transit at other times of the same star (star) and in white noise of the same size (white): the median over the phases of (value - truth) in %, the scatter of the values')
    print('(half of the 16th to 84th percentile range), and the scatter of value - truth in units of the posterior standard deviation. b: median of the values.')
    for v in ('run, best', 'run', 'smear, best', 'smear', 'smear+ld10', 'smear+star'):
        print(f"  {v + ('' if 'best' in v else ' (posterior median)')}")
        for i, r in out.items():
            line = f"    B{i} {len(r['star']):3d} phases"
            for name in ('star', 'white') + (('white b=0.5',) if v in ('smear', 'smear, best') else ()):
                k, b = (np.array([f[v][x] for f in r[name]]) for x in 'kb')
                sd = np.array([f[v.split(',')[0]]['dk'] for f in r[name]])
                spread = lambda x: np.diff(np.percentile(x, [15.87, 84.13]))[0] / 2
                line += f" | {name}: {pc(np.median(k))} +-{100 * spread(k):4.1f}, {spread(k / sd):.2f} errors (median {np.median(k / sd):+.2f}, beyond 2.5: {np.mean(np.abs(k / sd) > 2.5):4.0%}), b {np.median(b):.2f}"
            print(line)
    print('\nCorrelated noise. depth: the scatter of the depth the noise adds at other times (matched to the transit after the quadratic), star over white. here: that depth at the real transits, and in units of the star scatter.')
    print('beta after a quadratic per curve: 10 min of the folded curve as the verdict does; then per curve in bins of the ingress (20 min at least), 1 h and the transit; and the transit in the folded curve')
    for i, r in out.items():
        s, w = (np.std(r['amplitude'][n]) for n in ('star', 'white'))
        orders = ', '.join(f"{100 * np.std(r['amplitude'][n]):.2f}%" for n in ('star, linear', 'star, level only'))
        print(f"  B{i} depth {100 * s:.2f}% (linear, level only: {orders}) against {100 * w:.2f}%: {s / w:.2f}; here {pc(r['amplitude here'])}% ({r['amplitude here'] / s:+.1f}); beta " + ', '.join(f'{b:.2f}' for b in r['beta']))

    print('\nThe most likely of 10,000 posterior samples, which TransitFit reports, against the posterior median, Rp/R* in % from the truth. folded: 100 draws of the 10,000 for the curves the run folded, 16th, 50th')
    print('and 84th percentile, beside what the run reported. Then the same transit at other times of the star: median and scatter of both, and how often each is beyond 2.5 posterior standard deviations.')
    for i, r in json.load(open(f'{work}/best.json')).items():
        line = f"  B{i} folded " + ' '.join(pc(v) for v in np.percentile(r['folded'], [15.87, 50, 84.13])) + f" (run {pc(out[i]['run']['k'])}, posterior median {pc(out[i]['own posterior']['run']['k'])})"
        for v in ('run', 'smear'):
            b, k, sd = np.array([f[v] for f in r['phases']]).T
            spread = lambda x: np.diff(np.percentile(x, [15.87, 84.13]))[0] / 2
            line += f" | {v}: best {pc(np.median(b))} +-{100 * spread(b):4.1f}, {np.mean(np.abs(b / sd) > 2.5):4.0%}; median {pc(np.median(k))} +-{100 * spread(k):4.1f}, {np.mean(np.abs(k / sd) > 2.5):4.0%}"
        print(line)
    laws = json.load(open(f'{work}/ld.json'))
    print('\nCriterion 1: S/N of the check before the fit, and the depth it measured over the true one in mid-transit')
    for i in out:
        t = json.load(open(f'{store}/{i}.json'))
        with zipfile.ZipFile(glob.glob(f'{runs}/B{i}/firefly/*.zip')[-1]) as z:
            p = json.loads(z.read([n for n in z.namelist() if n.endswith('preflight.json')][0]))[0]
        depth = p['expected'] / (1 - shape(np.zeros(1), t['P'], t['k'], t['a'], t['b'], 'nonlinear', laws[i], True)[0])
        print(f"  B{i} S/N {p['snr']:.1f}, depth {p['depth'] * depth:.2f} +- {p['error'] * depth:.3f} ({(p['depth'] * depth - 1) / p['error'] / depth:+.1f} errors)")
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
    from firefly.supersample import required_factor
    print('\nThree things a run could look at: the length of an exposure over that of the ingress; the sub-exposures firefly/supersample.py would ask for (1: none); and a/R* against the star (the truth here, with 5% for its density) in the errors of both.')
    for i, r in out.items():
        t, (value, error) = json.load(open(f'{store}/{i}.json')), saved(runs, i)[0]['a/r*']
        a, factor = t['a'], required_factor(EXPOSURE, EXPOSURE, t['P'], t['k'], t['a'], t['inc'], r['own']['sigma'])
        print(f"  B{i} exposure / ingress {10 / r['ingress']:.1f}; sub-exposures {factor}; a/R* {value / a - 1:+.0%}: {(value - a) / math.hypot(error, 0.05 * a):+.1f}")
    likelihood(store, runs, work)


if __name__ == '__main__':
    what, *rest = sys.argv[1:]
    {'ld': ld, 'ldprior': ldprior, 'study': study, 'best': best, 'read': read}[what](*[os.path.abspath(os.path.expanduser(r)) if '/' in r else r for r in rest])
