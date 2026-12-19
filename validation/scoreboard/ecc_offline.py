"""
The offline test of ADR 0039 (the eccentricity in TESS-only fits), written before it was run. No TransitFit.

For a run of firefly 0.32.0 (a TESS-only folded fit, the capped window of ADR 0037) it re-fits the run's own curves (batman, a per-epoch
quadratic solved linearly) with four rules for the eccentricity, as maximum-a-posteriori fits (the priors enter as penalty terms):
  R0 circular: e = 0, omega = 90.
  R1 fixed at the archive's e and omega.
  R2 today's: e free with N(e0, 0.5 e0), omega free with N(w0, 0.5 |w0|), Rp/R*, a/R*, i as the data want.
  R3 ADR 0020's 2.45 rule, then the archive's own width: e = 0 if e0 < 2.45 error, else e free with N(e0, error), omega as R2.
and measures each arm's distance from the published medians (ps_all.csv) in published spreads, summed over Rp/R*, a/R* and i.
Criterion 1: R2 reproduces the real fit's e, a/R* and i within 3 of their errors, else the offline arms are not valid for the planet.
Use: python ecc_offline.py <zip of the run> '<planet>' <ps_all.csv> <e0> <e_err> <w0>
"""
import glob
import sys
import tempfile
import zipfile

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

zpath, planet, ps_csv = sys.argv[1:4]
e0, e_err, w0 = (float(x) for x in sys.argv[4:7])
folder = tempfile.mkdtemp()
zipfile.ZipFile(zpath).extractall(folder)
table = pd.read_csv(f'{folder}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
get = lambda k, d=None: float(np.atleast_1d(table.loc[k, 'Best'])[0]) if k in table.index else d
err = lambda k: float(np.atleast_1d(table.loc[k, 'Error'])[0]) if k in table.index and table.loc[k, 'Error'] not in ('-',) else float('nan')
P, T0, a0, i0, k0 = get('P'), get('t0'), get('a/r*'), get('inc'), get('rp/r*')
q0, q1 = get('q0'), get('q1')
u = [2 * np.sqrt(q0) * q1, np.sqrt(q0) * (1 - 2 * q1)]

ps = pd.read_csv(ps_csv)
ps = ps[ps.pl_name == planet]
pub = {}
for col, name in (('pl_ratror', 'Rp/R*'), ('pl_ratdor', 'a/R*'), ('pl_orbincl', 'i')):
    v = ps[col].dropna().values
    med = np.median(v)
    pub[name] = (med, 1.4826 * np.median(np.abs(v - med)), v.min(), v.max(), len(v))

curves = []
for f in sorted(glob.glob(f'{folder}/{planet}/mastDownload/*/split_curve_*.csv')):
    d = pd.read_csv(f)
    t = d.Time.values
    ph = ((t - T0) / P + 0.5) % 1 - 0.5
    if len(ph) > 50:
        curves.append((ph * P, d.Flux.values, d['Flux_err'].values))


def model_resid(rp, a, inc, e, w):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, rp, a, min(inc, 90.), e, w, u, 'quadratic'
    out = []
    for tau, f, s in curves:
        m = batman.TransitModel(p, tau).light_curve(p)
        A = np.column_stack([m, m * tau, m * tau ** 2]) / s[:, None]
        c, *_ = np.linalg.lstsq(A, f / s, rcond=None)
        out.append(f / s - A @ c)
    return np.concatenate(out)


def fit(free_e, e_fixed=0.0, w_fixed=90.0, e_width=None, w_width=None):
    def resid(x):
        e, w = (x[3], x[4]) if free_e else (e_fixed, w_fixed)
        r = model_resid(x[0], x[1], x[2], e, w)
        if free_e:
            r = np.concatenate([r, [(e - e0) / e_width, (w - w0) / w_width]])
        return r
    x0, lo, hi, sc = [k0, a0, i0], [0.01, 1.5, 50.], [0.5, 30., 90.], [1e-3, 0.05, 0.3]
    if free_e:
        x0 += [max(e0, 1e-3), w0]
        lo += [0., -360.]
        hi += [0.6, 360.]
        sc += [5e-3, 10.]
    r = least_squares(resid, x0, bounds=(lo, hi), x_scale=sc, diff_step=1e-4, max_nfev=60)
    return list(r.x[:3]) + [r.x[3] if free_e else e_fixed]


ecc_fixed_by_rule = e0 < 2.45 * e_err
arms = {
    'R0 circular': fit(False),
    'R1 archive e,w fixed': fit(False, e0, w0),
    'R2 today (0.5 e0)': fit(True, e_width=0.5 * e0, w_width=0.5 * abs(w0)),
    'R3 2.45 rule + archive width': fit(False) if ecc_fixed_by_rule else fit(True, e_width=e_err, w_width=0.5 * abs(w0)),
}
print(f'{planet}: {len(curves)} curves; archive e {e0} +- {e_err} (e/error {e0 / e_err:.1f}), omega {w0}; the 2.45 rule {"fixes e = 0" if ecc_fixed_by_rule else "keeps e free"}')
print(f"{'':8s} {'published median (spread; range; n)':44s} {'real fit':>10s} " + ' '.join(f'{k[:14]:>14s}' for k in arms))
names = ['Rp/R*', 'a/R*', 'i']
real = [k0, a0, i0]
dist = {k: 0.0 for k in arms}
for j, name in enumerate(names):
    med, sp, lo, hi, n = pub[name]
    print(f'{name:8s} {med:9.5g} ({sp:.2g}; {lo:.5g} to {hi:.5g}; {n})'.ljust(53) + f'{real[j]:10.5g} ' + ' '.join(f'{v[j]:14.5g}' for v in arms.values()))
    for k, v in arms.items():
        dist[k] += abs(v[j] - med) / sp
print(f"{'e':8s} {'':44s} {get('ecc'):10.4g} " + ' '.join(f'{v[3]:14.4g}' for v in arms.values()))
print('summed distance in published spreads: ' + ', '.join(f'{k} {d:.2f}' for k, d in dist.items()))
r2 = arms['R2 today (0.5 e0)']
c1 = [abs(r2[0] - real[0]) <= 3 * err('rp/r*'), abs(r2[1] - real[1]) <= 3 * err('a/r*'), abs(r2[2] - real[2]) <= 3 * err('inc')]
print(f'criterion 1 (R2 offline within 3 errors of the real fit, Rp/R*, a/R*, i): {all(c1)} {c1}')
for k in arms:
    if k != 'R2 today (0.5 e0)':
        diff = dist['R2 today (0.5 e0)'] - dist[k]
        print(f'  {k}: {"better" if diff > 1 else "worse" if diff < -1 else "no change"} than today by {diff:+.2f} spreads')
