"""
The prototype of ADR 0045: a fast fit of the folded curve for the centre and width of the geometry priors, and the per-curve starting values that the same
closed form gives. Not part of the package; nothing here is imported by Firefly.

The model is that of validation/marginal/marginal.py (TransitFit's own: `flux = L m(theta) + a1 tau + a2 tau^2` per curve). Given the shape (Rp/R*, a/R*, b) each
curve's L, a1 and a2 are found by linear least squares, so the fit has three parameters; P and t0 are the data ephemeris the run already measured (they are
in the run's Priors.csv). The limb darkening is fixed.
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'marginal'))
import marginal as mg  # noqa: E402

RP_BOUNDS = (0.003, 0.6)
A_BOUNDS = (1.2, 60.0)


def inclination(a, b):
    return float(np.degrees(np.arccos(min(b / a, 1.0))))


class Fold:
    '''The curves of one run on a fixed ephemeris and limb darkening, with the model and the closed-form solve.'''

    def __init__(self, curves, P, t0, u, order=2):
        self.data = mg.Data(curves, order)
        self.P, self.t0, self.u = P, t0, u
        x = ((self.data.t - t0) / P + 0.5) % 1.0 - 0.5
        self.tau = x * P
        self.level = np.array([float(np.median(c[1])) for c in curves])       # the median flux of each curve, as it was before the division by it

    def solve(self, rp, a, b):
        '''(weighted residuals per point, the coefficients (n_curves, k), the normal matrices) of the shape (rp, a, b) with each curve's L, a1, a2 minimised out.'''
        d = self.data
        m = mg.transit_flux(self.tau, self.P, rp, a, inclination(a, b), self.u)
        N, bvec, ff = mg.design_sums(d, m, self.tau)
        c = np.linalg.solve(N, bvec[..., None])[..., 0]
        fitted = c[d.seg, 0] * m
        for j in range(1, d.k):
            fitted += c[d.seg, j] * self.tau ** j
        return (d.f - fitted) / d.e, c, N

    def residuals(self, theta):
        rp, a, b = theta
        return self.solve(rp, a, b)[0]

    def chi2_flat(self):
        '''chi-squared of a model with no transit (each curve a level and a baseline): the planet that is not there.'''
        d = self.data
        ones = np.ones_like(self.tau)
        N, bvec, ff = mg.design_sums(d, ones, self.tau)
        c = np.linalg.solve(N, bvec[..., None])[..., 0]
        return float(np.sum(ff - np.einsum('ij,ij->i', bvec, c)))


def profile_b(fold, best, reduced, step=0.05):
    '''
    chi-squared as a function of the impact parameter, with Rp/R* and a/R* refitted at each b (a profile), on a grid from 0. The values of a/R* and of the
    inclination at the b that lie within delta chi-squared of 1 (scaled by the reduced chi-squared) of the best are the 1 sigma range of the geometry along
    its degeneracy. At b = 0 the Jacobian of (rp, a, b) has no inclination information, so this is the error that holds there.
    '''
    top = min(1 + best['rp'] - 0.03, best['b'] + 0.7)
    grid = np.unique(np.r_[np.arange(0.0, top, step), best['b']])
    lower, upper = np.array([RP_BOUNDS[0], A_BOUNDS[0]]), np.array([RP_BOUNDS[1], A_BOUNDS[1]])
    rows = []
    for b in grid:
        x0 = np.clip([best['rp'], best['a']], lower + 1e-6, upper - 1e-6)
        try:
            sol = least_squares(lambda x: fold.residuals((x[0], x[1], b)), x0, bounds=(lower, upper), x_scale=[0.01, 1.0], diff_step=1e-4, max_nfev=40)
        except (np.linalg.LinAlgError, ValueError):
            continue
        rows.append((float(b), float(2 * sol.cost), float(sol.x[0]), float(sol.x[1])))
    chi_min = min(r[1] for r in rows)
    inside = [r for r in rows if r[1] - chi_min <= max(reduced, 1.0)]
    return dict(b_range=(min(r[0] for r in inside), max(r[0] for r in inside)),
                a_range=(min(r[3] for r in inside), max(r[3] for r in inside)),
                inc_range=(min(inclination(r[3], r[0]) for r in inside), max(inclination(r[3], r[0]) for r in inside)))


def starts_for(a_archive, rp_archive):
    return [(rp_archive, a_archive * fa, b0) for fa in (0.6, 1.0, 1.4) for b0 in (0.0, 0.4, 0.8)]


def fit_folded(fold, a_archive, rp_archive):
    '''
    The best fit of the folded curve and the modes within delta chi-squared of 9 of it. Returns a dict with: modes (best first; each with rp, a, b, inc,
    chi2, errors scaled by the reduced chi-squared), the flat-model chi-squared, the number of points and the time taken.
    '''
    began = time.time()
    n = len(fold.data.t)
    found = []
    lower, upper = np.array([RP_BOUNDS[0], A_BOUNDS[0], 0.0]), np.array([RP_BOUNDS[1], A_BOUNDS[1], 1.3])
    for start in starts_for(a_archive, rp_archive):
        x0 = np.clip(np.array(start, float), lower + 1e-6, upper - 1e-6)
        try:
            sol = least_squares(fold.residuals, x0, bounds=(lower, upper), x_scale=[0.01, 1.0, 0.1], diff_step=1e-4, max_nfev=60)
        except (np.linalg.LinAlgError, ValueError):
            continue
        chi2 = float(2 * sol.cost)
        found.append((chi2, sol))
    found.sort(key=lambda s: s[0])
    best_chi2 = found[0][0]
    modes = []
    for chi2, sol in found:
        rp, a, b = sol.x
        if chi2 - best_chi2 > 9:
            continue
        if any(abs(a - m['a']) / m['a'] < 0.10 and abs(b - m['b']) < 0.45 for m in modes):      # near b = 0 the likelihood is flat in b: one basin, not two
            continue
        J = sol.jac
        try:
            cov = np.linalg.inv(J.T @ J)
        except np.linalg.LinAlgError:
            cov = np.full((3, 3), np.nan)
        reduced = chi2 / max(n - 3 - fold.data.k * fold.data.n_curves, 1)
        err = np.sqrt(np.clip(np.diag(cov), 0, None) * reduced)
        # the error of the inclination from those of a and b (independent, an upper estimate: they are anticorrelated)
        inc_err = float(np.degrees(np.hypot(err[2] / a, b * err[1] / a ** 2) / max(np.sqrt(1 - (b / a) ** 2), 1e-3)))
        modes.append(dict(rp=float(rp), a=float(a), b=float(b), inc=inclination(a, b), chi2=chi2, reduced=reduced,
                          rp_err=float(err[0]), a_err=float(err[1]), b_err=float(err[2]), inc_err=inc_err,
                          at_bound=bool(rp <= RP_BOUNDS[0] * 1.01 or rp >= RP_BOUNDS[1] * 0.99 or a <= A_BOUNDS[0] * 1.01 or a >= A_BOUNDS[1] * 0.99)))
    for m in modes:
        prof = profile_b(fold, m, m['reduced'])
        m['profile'] = prof
        # the error that sets a prior is the larger of the Jacobian's and the half-range along the degeneracy, and is never undefined
        at_zero = m['b'] < 0.03                     # on the bound b = 0 the Jacobian is singular (NaN, or an error of hundreds of degrees): the profile alone is used
        jac_a, jac_inc = (0.0, 0.0) if at_zero else (np.nan_to_num(m['a_err']), np.nan_to_num(m['inc_err']))
        m['a_err'] = float(max(jac_a, m['a'] - prof['a_range'][0], prof['a_range'][1] - m['a']))
        m['inc_err'] = float(max(jac_inc, m['inc'] - prof['inc_range'][0], prof['inc_range'][1] - m['inc']))
    return dict(modes=modes, chi2_flat=fold.chi2_flat(), n=n, starts=len(found), seconds=round(time.time() - began, 1))


def trust(result, a_archive, a_width, inc_archive, inc_width, minimum_improvement=100.0):
    '''(trusted, the reasons it was not). The rules of ADR 0045.'''
    reasons = []
    best = result['modes'][0]
    if result['chi2_flat'] - best['chi2'] < minimum_improvement:
        reasons.append(f'the transit improves on a flat model by only {result["chi2_flat"] - best["chi2"]:.0f}')
    if best['b'] >= 1 + best['rp'] - 0.02:
        reasons.append(f'b {best["b"]:.2f} is at or above 1 + Rp/R* ({1 + best["rp"]:.2f}): no transit')
    # a grazing transit (b + Rp/R* above 1) is allowed: the fit finds it, but a/R*, b and Rp/R* are then strongly degenerate, so the prior is not narrowed
    if not (np.isfinite(best['a_err']) and np.isfinite(best['inc_err']) and best['a_err'] > 0 and best['inc_err'] > 0):
        reasons.append('an error is undefined')
    if best['at_bound']:
        reasons.append('the solution is at a bound')
    if len(result['modes']) > 1:
        reasons.append(f'{len(result["modes"])} modes within delta chi-squared of 9 (a/R* ' + ' and '.join(f'{m["a"]:.2f}' for m in result['modes']) + ')')
    if abs(best['a'] - a_archive) > 3 * a_width:
        reasons.append(f'a/R* {best["a"]:.2f} is more than 3 sigma from the archive {a_archive:.2f}')
    if abs(best['inc'] - inc_archive) > 3 * inc_width:
        reasons.append(f'the inclination {best["inc"]:.1f} is more than 3 sigma from the archive {inc_archive:.1f}')
    return not reasons, reasons


def proposed_prior(best, a_archive, a_width, inc_archive, inc_width, k=5.0, floor_a=0.02, floor_inc=0.5):
    '''The priors the fast fit would set: Gaussian at the fit with k times its error (and the floors), and how much smaller they are than the archive's, in nats.'''
    wa = max(k * best['a_err'], floor_a * best['a'])
    wi = max(k * best['inc_err'], floor_inc)
    wa, wi = min(wa, a_width), min(wi, inc_width)                # never wider than the archive's prior
    return dict(a=(best['a'], wa), inc=(best['inc'], wi), ln_volume_a=float(np.log(a_width / wa)), ln_volume_inc=float(np.log(inc_width / wi)),
                grazing=bool(best['b'] + best['rp'] > 1))


def per_curve(fold, best, order=2, norm_width=1.33, coefficient_limit=1000.0, k=5.0):
    '''
    The closed-form level and baseline of every curve at the best fit, with their errors, and what narrowing of the prior they would allow.

    The level L is in units of the curve's own median flux, so TransitFit's `norm` is 1 / (L x median); its prior is 0.5 / max to 1.5 / min of the curve's flux,
    about `norm_width` (1) of the level wide. The baseline coefficients a_j are bounded by +-`coefficient_limit` (the TESS-only default, in electrons per second
    per day to the power j): in units of the curve's median flux that is coefficient_limit / median.
    '''
    rp, a, b = best['rp'], best['a'], best['b']
    resid, c, N = fold.solve(rp, a, b)
    d = fold.data
    out = []
    for i in range(d.n_curves):
        cov = np.linalg.inv(N[i])
        sl = d.seg == i
        reduced = float(np.sum(resid[sl] ** 2) / max(d.counts[i] - d.k, 1))
        sigma = np.sqrt(np.diag(cov) * reduced)
        row = dict(level=float(c[i, 0]), level_err=float(sigma[0]))
        row['ln_narrowing_level'] = float(np.log(norm_width / (2 * k * sigma[0])))
        for j in range(1, d.k):
            row[f'a{j}'], row[f'a{j}_err'] = float(c[i, j]), float(sigma[j])
            limit = coefficient_limit / fold.level[i]                       # the bound in units of the curve's median flux
            row[f'ln_narrowing_a{j}'] = float(np.log(2 * limit / (2 * k * sigma[j])))
        row['reduced_chi2'] = reduced
        out.append(row)
    return out
