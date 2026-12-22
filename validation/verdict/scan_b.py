"""
Does another solution fit a finished run's light curves as well as its own (ADR 0063)? A tool, not part of the package: it did not meet its acceptance test.

    found = scan('firefly/HD 3167 b')      # {'run': ..., 'rows': [...], 'rows_no_prior': [...], ...} or {'skipped': why}
    compare(found)                         # what differs from the run's solution and fits as well, or better

The run's detrended curves are fitted again at fixed impact parameters from 0 to 1 + Rp/R*: at each one Rp/R*, a/R* and the limb darkening are refitted, and each
curve's level and quadratic baseline with them in closed form, so that the detrending, made under the run's own solution, does not favour it. No sampler is
used and nothing of the run changes. It tests the sampler and the degeneracy of the geometry, not the model: a misfit common to every b is not seen.
"""
import glob
import math
import os
import re
import sys
import time
from pathlib import Path

import batman
import numpy as np
from pandas import read_csv
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.fast_fit import Data, design_sums  # noqa: E402
from firefly.utils.binning import red_noise_beta  # noqa: E402
from firefly.utils.geometry import impact_parameter  # noqa: E402

STEP = 0.05                 # of the grid in b
FINE = 4.                   # the grid is made finer where chi-squared rises through this much above its lowest
BIN_MINUTES = 10            # of the red noise, as in the verdict
A_LOW, A_HIGH = 1.05, 1000.
DIFFERENT = {'a': 0.10, 'k': 0.05}      # the relative difference from the run's value that makes another solution another one (ADR 0049's "far")


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def read_run(folder):
    '''
    What the scan needs from a run folder, a dict: the run's `k`, `a`, `inc`, `b`, `P`, `ecc`, `w` and `u` with the errors of k, a and u, its `priors` ({'a': (centre, width),
    'inc': (centre, width), 'k': (low, high)}, those that are there; a in stellar radii) and `curves`, a list of (days from conjunction, flux, error), one per epoch. Raises ValueError with
    the reason if the run is one the scan does not cover.
    '''
    table = read_csv(os.path.join(folder, 'output_parameters', 'Complete_results.csv'))
    if (table.Parameter == 'rp/r*').sum() != 1:
        raise ValueError('more than one filter')
    first = {}
    for row in table.itertuples():
        first.setdefault(row.Parameter, (_number(row.Best), _number(row.Error)))
    value = lambda name: first.get(name, (math.nan, math.nan))
    (k, k_err), (a, a_err), (inc, _), (period, _) = (value(name) for name in ('rp/r*', 'a/r*', 'inc', 'P'))
    ecc, w = value('ecc')[0], value('w')[0]
    ecc, w = (ecc, w) if math.isfinite(ecc) and math.isfinite(w) else (0., 90.)
    u, u_err = zip(value('u0'), value('u1'))
    if not all(math.isfinite(v) for v in (k, a, inc, period, *u)):
        raise ValueError('no quadratic limb darkening' if math.isfinite(k + a + inc + period) else 'a value of the run is not finite')
    b = abs(impact_parameter(a, inc, ecc, w))
    if b >= 1 + k or a <= A_LOW:
        raise ValueError('the run has no transit')
    priors, per_au = {}, a / value('a/AU')[0]
    try:
        rows = read_csv(glob.glob(os.path.join(glob.escape(folder), '* Priors.csv'))[0]).set_index('Parameter')
        for name, unit in (('a', per_au), ('inc', 1.)):
            if name in rows.index and rows.loc[name, 'Distribution'] == 'gaussian' and math.isfinite(unit):
                priors[name] = (_number(rows.loc[name, 'Input_A']) * unit, _number(rows.loc[name, 'Input_B']) * unit)
        if 'rp' in rows.index and rows.loc['rp', 'Distribution'] == 'uniform':
            priors['k'] = (_number(rows.loc['rp', 'Input_A']), _number(rows.loc['rp', 'Input_B']))
    except (IndexError, KeyError, OSError):
        pass
    curves = []
    for path in sorted(glob.glob(os.path.join(glob.escape(folder), 'fitted_lightcurves', 't0_f*_e*_detrended.csv'))):
        d = read_csv(path)
        columns = np.array([d[c].to_numpy(float) for c in ('Phase', 'Normalised flux', 'Flux uncertainty')])
        phase, flux, error = columns[:, np.all(np.isfinite(columns), axis=0) & (columns[2] > 0)]
        if len(flux) > 5:
            curves.append((((phase + 0.5) % 1.0 - 0.5) * period, flux, error))
    if not curves:
        raise ValueError('no fitted curves')
    return dict(k=k, k_err=k_err, a=a, a_err=a_err, inc=inc, b=b, P=period, ecc=ecc, w=w, u=u, u_err=u_err, priors=priors, curves=curves)


class Refit:
    '''The curves of a run, and the fit of the shape at a fixed impact parameter. `baseline=False` keeps each curve's level and baseline as the run left them.'''

    def __init__(self, run, baseline=True):
        self.run, self.baseline = run, baseline
        reach = max(float(np.max(np.abs(c[0]))) for c in run['curves'])
        self.data = Data([(t / reach, f, e) for t, f, e in run['curves']], order=2)
        self.time = self.data.t * reach
        if not baseline:                    # Data divides each curve by its median: undone, the level is part of what is held
            self.flux, self.error = (np.concatenate([c[i] for c in run['curves']]) for i in (1, 2))
        self.scale = 1.                     # of the errors: set from the scatter and the red noise
        self.widths = np.maximum(np.nan_to_num(run['u_err']), 0.01)
        self.bend = (1 + run['ecc'] * math.sin(math.radians(run['w']))) / (1 - run['ecc'] ** 2)       # cos i = b bend / a

    def inclination(self, a, b):
        return math.degrees(math.acos(min(b * self.bend / a, 1.)))

    def residuals(self, k, a, b, u):
        '''(flux - model) over the error of every point, not rescaled.'''
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., self.run['P'], k, a, self.inclination(a, b), self.run['ecc'], self.run['w'], list(u), 'quadratic'
        near = np.abs(self.time) < longest_half(self.run['P'], k, a, self.run['ecc'])         # the model is 1 everywhere else, and batman would take most of the time there
        m = np.ones(len(self.time))
        if near.any():
            m[near] = batman.TransitModel(p, self.time[near]).light_curve(p)
        if not self.baseline:
            return (self.flux - m) / self.error
        d = self.data
        N, right, _ = design_sums(d, m, d.t)
        N[:, range(d.k), range(d.k)] *= 1 + 1e-10                       # a curve with too few points for its polynomial
        c = np.linalg.solve(N, right[..., None])[..., 0][d.seg]
        return (d.f - c[:, 0] * m - d.t * (c[:, 1] + d.t * c[:, 2])) / d.e

    def fit(self, b, start, prior):
        '''The best shape at the impact parameter `b` from `start` (k, a, u1, u2), as a dict with chi2 (rescaled, priors included if `prior`), or None if it cannot be fitted.'''
        run, priors = self.run, self.run['priors'] if prior else {}
        k_low, k_high = priors.get('k', (0.2 * run['k'], 4 * run['k']))
        lower, upper = np.array([k_low, max(A_LOW, b * self.bend * 1.0001), 0., -0.3]), np.array([k_high, A_HIGH, 1., 0.8])

        def residuals(x):
            terms = [self.residuals(x[0], x[1], b, x[2:]) / self.scale, (x[2:] - run['u']) / self.widths]
            if 'a' in priors:
                terms.append([(x[1] - priors['a'][0]) / priors['a'][1]])
            if 'inc' in priors:
                terms.append([(self.inclination(x[1], b) - priors['inc'][0]) / priors['inc'][1]])
            return np.concatenate(terms)

        try:
            x0 = np.clip(start, lower + 1e-6 * np.abs(lower) + 1e-9, upper - 1e-6 * upper)
            found = least_squares(residuals, x0, bounds=(lower, upper), x_scale=[0.02 * run['k'], 0.05 * run['a'], 0.05, 0.05], diff_step=1e-4, ftol=1e-7, xtol=1e-6, gtol=1e-12, max_nfev=25)
        except (np.linalg.LinAlgError, ValueError):
            return None
        k, a, *u = (float(v) for v in found.x)
        return dict(b=float(b), chi2=float(2 * found.cost), k=k, a=a, inc=self.inclination(a, b), u=u)

    def profile(self, prior):
        '''The rows of `fit` on a grid of b from 0 to 1 + Rp/R* and at the run's own b, going out from there with each solution as the start of the next; in the order of b.'''
        run = self.run
        top = 1 + (run['priors'].get('k', (0, 1.5 * run['k']))[1] if prior else 1.5 * run['k'])
        grid = np.arange(0., top, STEP)
        rows = []
        first = self.fit(run['b'], (run['k'], run['a'], *run['u']), prior)
        if first is None:
            raise ValueError("the run's own solution could not be fitted again")
        rows.append(first)
        for side in (grid[grid < run['b'] - 1e-3][::-1], grid[grid > run['b'] + 1e-3]):
            last = first
            for b in side:
                row = self.fit(b, (last['k'], last['a'] * _duration_ratio(last, b), *last['u']), prior)
                if row:
                    rows.append(row)
                    last = row
        for _ in range(3):                      # halve the steps beside the lowest point and at the ends of the range that fits as well: 0.05 is wide where the ingress is resolved
            rows.sort(key=lambda r: r['b'])
            lowest = min(r['chi2'] for r in rows)
            inside = [r['chi2'] - lowest <= FINE for r in rows]
            for i in [i for i in range(len(rows) - 1) if inside[i] != inside[i + 1] or 0. in (rows[i]['chi2'] - lowest, rows[i + 1]['chi2'] - lowest)]:
                near = rows[i] if rows[i]['chi2'] < rows[i + 1]['chi2'] else rows[i + 1]
                b = (rows[i]['b'] + rows[i + 1]['b']) / 2
                rows.append(self.fit(b, (near['k'], near['a'] * _duration_ratio(near, b), *near['u']), prior) or near)
        return sorted(rows, key=lambda r: r['b'])


def longest_half(period, k, a, ecc=0.):
    '''Half the longest transit (days) of a planet of radius `k` at `a`, whatever its impact parameter and argument of periastron: an upper bound.'''
    reach = (1 + k) / (a * (1 - ecc))
    if reach >= 1:
        return math.inf
    return 1.001 * period / (2 * math.pi) * math.asin(reach) * (1 - ecc ** 2) ** 1.5 / (1 - ecc) ** 2


def _duration_ratio(row, b):
    '''The change of a/R* that keeps the duration of `row` when b changes: the ridge along which the next solution is looked for.'''
    chord = lambda value: math.sqrt(max((1 + row['k']) ** 2 - value ** 2, 0.02))
    return chord(b) / chord(row['b'])


def rescaling(refit, row):
    '''The factor on the errors from the solution `row`: the square root of the reduced chi-squared times the red noise (beta) of the folded residuals, if that is above 1.'''
    r = refit.residuals(row['k'], row['a'], row['b'], row['u'])
    free = refit.data.k * refit.data.n_curves if refit.baseline else 0
    reduced = float(np.sum(r ** 2)) / max(len(r) - free - 4, 1)
    order = np.argsort(refit.time)
    error = refit.data.e
    beta = float(red_noise_beta(refit.time[order], (r * error)[order], error[order], BIN_MINUTES / 1440))
    return math.sqrt(reduced) * max(beta if math.isfinite(beta) else 1., 1.)


def scan(folder, baseline=True):
    '''
    The profiles over the impact parameter of the run in `folder`, a dict: `run` (its k, a, b with the errors), `rows` (with the run's priors) and `rows_no_prior`, each a list of
    dicts with b, chi2 (errors rescaled by `scale`), k, a, inc and u, and `seconds`. {'skipped': why} for a run the scan does not cover.
    '''
    began = time.time()
    try:
        run = read_run(folder)
    except ValueError as e:
        return {'skipped': str(e)}
    refit = Refit(run, baseline)
    first = refit.fit(run['b'], (run['k'], run['a'], *run['u']), False)
    if first:
        refit.scale = rescaling(refit, first)
    free = refit.profile(False)
    refit.scale = rescaling(refit, min(free, key=lambda r: r['chi2']))
    free = refit.profile(False)
    rows = refit.profile(True)
    return dict(run={key: run[key] for key in ('k', 'k_err', 'a', 'a_err', 'b')}, scale=refit.scale, points=len(refit.time), curves=len(run['curves']), rows=rows, rows_no_prior=free,
                seconds=round(time.time() - began, 1))


def compare(found, as_good, errors, better, rows='rows'):
    '''
    What of a `scan` differs from the run's own solution by an amount that matters (`DIFFERENT`, and more than `errors` of the run's own errors) and fits as well. Returns a dict:
    `outcome` ('better': another solution is lower in chi-squared by more than `better`; 'as good': one lies within `as_good` of the lowest; 'only': neither), `delta` (how far the
    run's own b lies above the lowest), `best` (the lowest row) and `b`, `a`, `k` ((least, most) over the rows within `as_good` of the lowest). `rows` names the profile.
    '''
    run, table = found['run'], found[rows]

    def different(row):
        return any(abs(row[p] / run[p] - 1) > least and not abs(row[p] - run[p]) <= errors * run[f'{p}_err'] for p, least in DIFFERENT.items())

    best = min(table, key=lambda r: r['chi2'])
    own = min(table, key=lambda r: abs(r['b'] - run['b']))
    inside = [r for r in table if r['chi2'] - best['chi2'] <= as_good]
    delta = own['chi2'] - best['chi2']
    outcome = 'better' if delta > better and different(best) else 'as good' if any(different(r) for r in inside) else 'only'
    return dict(outcome=outcome, delta=delta, best={key: best[key] for key in ('b', 'a', 'k')}, **{p: (min(r[p] for r in inside), max(r[p] for r in inside)) for p in ('b', 'a', 'k')})
