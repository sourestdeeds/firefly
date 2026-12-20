"""
The prototype of ADR 0042: a transit fit that samples only the planet's parameters and marginalises each curve's level and baseline analytically.

Not part of the package; nothing here is imported by Firefly. The model is TransitFit's own (detrending_funcs.py, _likelihood.py of 4.3.0):
`flux = L m(theta) + a1 tau + a2 tau^2 (+ ...)` per curve, tau the time from the conjunction nearest each point, L = 1 / norm, Gaussian errors. Given
theta this is linear in (L, a1, a2), so with flat priors on them
    ln L(theta) = -n ln s - chi2_min / (2 s^2) + k ln s - 1/2 ln |A^T C^-1 A|   (+ constant)
where s scales the errors (1 unless it is sampled), n the points of the curve and k the number of linear parameters. The determinant term depends on
theta through m: leaving it out gives the profile likelihood, which is not the marginal.
"""
import glob
import io
import json
import os
import re
import tempfile
import zipfile

import batman
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri

R_SUN_PER_AU = 215.032
ORDER = 2                      # TransitFit's default detrending order in Firefly


class Data:
    '''All curves of one run concatenated, with what the vectorised likelihood needs.'''

    def __init__(self, curves, order=ORDER):
        '''`curves`: a list of (time, flux, error) arrays. Flux and errors of each curve are divided by that curve's median flux (conditioning; L absorbs it).'''
        self.order = order
        t, f, e, seg = [], [], [], []
        for k, (tt, ff, ee) in enumerate(curves):
            med = float(np.median(ff))
            t.append(np.asarray(tt, float))
            f.append(np.asarray(ff, float) / med)
            e.append(np.asarray(ee, float) / med)
            seg.append(np.full(len(tt), k))
        self.t, self.f, self.e = np.concatenate(t), np.concatenate(f), np.concatenate(e)
        self.seg = np.concatenate(seg)
        self.n_curves = len(curves)
        self.starts = np.r_[0, np.flatnonzero(np.diff(self.seg)) + 1]
        self.counts = np.diff(np.r_[self.starts, len(self.t)])
        self.w = 1.0 / self.e ** 2
        self.k = order + 1                     # L and a_1 .. a_order


def transit_flux(tau, P, rp, a, inc, u):
    '''batman at times `tau` measured from the conjunction (t0 = 0), circular orbit, quadratic limb darkening.'''
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0.0, P, rp, a, min(inc, 90.0), 0.0, 90.0, list(u), 'quadratic'
    return batman.TransitModel(p, tau).light_curve(p)


def design_sums(data, m, tau):
    '''Per-curve normal equations N (n_curves, k, k), b (n_curves, k) and the weighted sum of squares of the flux, for the columns [m, tau, tau^2, ...].'''
    cols = [m] + [tau ** j for j in range(1, data.order + 1)]
    w, f, s = data.w, data.f, data.starts
    N = np.empty((data.n_curves, data.k, data.k))
    b = np.empty((data.n_curves, data.k))
    for i in range(data.k):
        b[:, i] = np.add.reduceat(w * f * cols[i], s)
        for j in range(i, data.k):
            N[:, i, j] = N[:, j, i] = np.add.reduceat(w * cols[i] * cols[j], s)
    ff = np.add.reduceat(w * f * f, s)
    return N, b, ff


def ln_marginal(data, P, t0, rp, a, inc, u, scale=1.0, profile=False):
    '''
    ln L(theta) summed over the curves, the level and baseline of each integrated out (or, with profile=True, only minimised: the profile likelihood).
    A planet that misses the star gives a flat model, a finite likelihood that is the same for every such theta (a plateau, as in TransitFit); with the
    level and baseline integrated out it is always worse than a transit model that fits a real transit, so the sampler climbs off it.
    '''
    x = ((data.t - t0) / P + 0.5) % 1.0 - 0.5
    tau = x * P
    m = transit_flux(tau, P, rp, a, inc, u)
    N, b, ff = design_sums(data, m, tau)
    try:
        c = np.linalg.solve(N, b[..., None])[..., 0]
    except np.linalg.LinAlgError:
        return -np.inf
    chi2 = ff - np.einsum('ij,ij->i', b, c)
    sign, logdet = np.linalg.slogdet(N)
    if np.any(sign <= 0):
        return -np.inf
    n = data.counts
    ln_s = np.log(scale)
    out = -n * ln_s - chi2 / (2 * scale ** 2)
    if not profile:
        out = out + data.k * ln_s - 0.5 * logdet
    return float(np.sum(out))


# ---- priors, from the run's own Priors.csv --------------------------------------------------------------------------------------------------------
class Prior:
    '''The unit-cube transform of ADR 0042: P, t0 Gaussian, a (AU, as a/R*) Gaussian, i Gaussian truncated at 90, Rp/R* uniform, q0 and q1 uniform, optional ln s.'''

    def __init__(self, priors_csv, host_r, free_scale=False):
        '''`host_r` is the star's radius in solar radii: the saved Priors.csv holds the semi-major axis in AU only (the host values are not in it).'''
        pr = pd.read_csv(priors_csv).set_index('Parameter')
        get = lambda name, col: float(pr.loc[name, col])
        self.P = (get('P', 'Input_A'), get('P', 'Input_B') if str(pr.loc['P', 'Distribution']) == 'gaussian' else 0.0)
        self.t0 = (get('t0', 'Input_A'), get('t0', 'Input_B'))
        self.a = (get('a', 'Input_A') * R_SUN_PER_AU / host_r, get('a', 'Input_B') * R_SUN_PER_AU / host_r)
        self.inc = (get('inc', 'Input_A'), get('inc', 'Input_B'))
        rp = pr.loc[pr.index == 'rp'].iloc[0]
        self.rp = (float(rp['Input_A']), float(rp['Input_B']))
        self.free_scale = free_scale
        self.names = ['P', 't0', 'a/R*', 'inc', 'Rp/R*', 'q0', 'q1'] + (['scale'] if free_scale else [])
        self.ndim = len(self.names)

    def __call__(self, cube):
        P = self.P[0] + self.P[1] * ndtri(np.clip(cube[0], 1e-12, 1 - 1e-12)) if self.P[1] > 0 else self.P[0]
        t0 = self.t0[0] + self.t0[1] * ndtri(np.clip(cube[1], 1e-12, 1 - 1e-12))
        a = self.a[0] + self.a[1] * ndtri(np.clip(cube[2], 1e-12, 1 - 1e-12))
        top = ndtr((90.0 - self.inc[0]) / self.inc[1])                         # the inclination is truncated at 90 (TransitFit clips it)
        inc = self.inc[0] + self.inc[1] * ndtri(np.clip(cube[3] * top, 1e-12, 1 - 1e-12))
        rp = self.rp[0] + (self.rp[1] - self.rp[0]) * cube[4]
        out = [P, t0, a, inc, rp, cube[5], cube[6]]
        if self.free_scale:
            out.append(float(np.exp(np.log(0.5) + (np.log(5.0) - np.log(0.5)) * cube[7])))     # log-uniform from 0.5 to 5
        return np.array(out)


def q_to_u(q0, q1):
    '''Kipping (2013): the quadratic coefficients from (q0, q1).'''
    r = np.sqrt(q0)
    return 2 * r * q1, r * (1 - 2 * q1)


def make_loglike(data, free_scale=False, profile=False):
    def loglike(theta):
        P, t0, a, inc, rp, q0, q1 = theta[:7]
        if a <= 1.0 or rp <= 0 or inc <= 0:
            return -1e30
        value = ln_marginal(data, P, t0, rp, a, inc, q_to_u(q0, q1), scale=theta[7] if free_scale else 1.0, profile=profile)
        return value if np.isfinite(value) else -1e30
    return loglike


# ---- running a fit ------------------------------------------------------------------------------------------------------------------------------
def load_run(zip_path, planet):
    '''(curves, Priors.csv path in a scratch folder, TransitFit's summary_output as a dict, the star's radius in solar radii) from a finished run's zip; the radius is read from the printed priors table of the run's log.txt.'''
    folder = tempfile.mkdtemp(prefix='marginal_')
    zipfile.ZipFile(zip_path).extractall(folder)
    files = sorted(glob.glob(f'{folder}/{planet}/mastDownload/*/split_curve_*.csv'), key=lambda p: int(re.search(r'split_curve_(\d+)', p)[1]))
    curves = []
    for path in files:
        d = pd.read_csv(path)
        if len(d) > 30:
            curves.append((d.Time.values, d.Flux.values, d['Flux_err'].values))
    summary = pd.read_csv(f'{folder}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
    transitfit = {k: (float(np.atleast_1d(summary.loc[k, 'Best'])[0]), summary.loc[k, 'Error'] if not isinstance(summary.loc[k, 'Error'], pd.Series) else summary.loc[k, 'Error'].iloc[0])
                  for k in ('P', 't0', 'a/r*', 'inc', 'rp/r*') if k in summary.index}
    log = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(zip_path)))), 'log.txt')
    host_r = None
    if os.path.exists(log):
        m = re.search(r'\|\s*host_r\s*\|[^|]*\|\s*([0-9.]+)\s*\|', open(log).read())
        host_r = float(m[1]) if m else None
    return curves, f'{folder}/{planet}/{planet} Priors.csv', transitfit, host_r


def quantiles(samples, weights, qs=(0.16, 0.5, 0.84)):
    order = np.argsort(samples)
    cum = np.cumsum(weights[order])
    cum /= cum[-1]
    return [float(np.interp(q, cum, samples[order])) for q in qs]


def fit(curves, priors_csv, host_r, nlive=500, seed=1, free_scale=False, profile=False, pool=None, queue_size=None):
    '''Run dynesty on the marginal likelihood. Returns a dict: per parameter (16, 50, 84 percent), the highest-likelihood sample, log Z, evaluations.'''
    import dynesty
    data = Data(curves)
    prior = Prior(priors_csv, host_r, free_scale=free_scale)
    rng = np.random.default_rng(seed)
    kw = dict(pool=pool, queue_size=queue_size) if pool is not None else {}
    sampler = dynesty.NestedSampler(make_loglike(data, free_scale, profile), prior, prior.ndim, nlive=nlive, sample='rslice', slices=prior.ndim * 2, rstate=rng, **kw)
    sampler.run_nested(print_progress=False, dlogz=0.1 * (1 + 0.001 * nlive))
    res = sampler.results
    w = np.exp(res.logwt - res.logz[-1])
    thetas = np.array([prior(u) for u in res.samples_u])
    out = {'names': prior.names, 'logz': float(res.logz[-1]), 'ncall': int(np.sum(res.ncall)), 'niter': int(res.niter), 'n_curves': data.n_curves, 'n_points': int(len(data.t))}
    out['quantiles'] = {name: quantiles(thetas[:, i], w) for i, name in enumerate(prior.names)}
    best = thetas[int(np.argmax(res.logl))]
    out['max_likelihood'] = {name: float(best[i]) for i, name in enumerate(prior.names)}
    b = thetas[:, 2] * np.cos(np.radians(thetas[:, 3]))
    out['b'] = quantiles(b, w)
    out['p_no_transit'] = float(np.sum(w[b > 1 + thetas[:, 4]]) / np.sum(w))
    return out
