"""
The out-of-sample check of the window cap (ADR 0037, round 2), no TransitFit beyond the run being read.

For a run of firefly 0.32.0 (the window capped at 0.15 of the orbit) this prints, for Rp/R*, a/R* and i:
  the published median and range (NASA `ps` table, computed from ps_all.csv);
  the run's own TransitFit result (the capped window);
  an offline re-fit of the run's own capped curves (batman, a per-epoch quadratic solved linearly), which must agree with it
    (criterion 1: within 3 errors), else the offline model is not valid for the planet;
  an offline re-fit of curves cut again from the run's sector files with the old window (12 transit durations): the "wide" arm.
It then applies criteria 2 to 4 of the ADR.
Use: python window_outofsample.py <zip of the run> '<planet name>' <ps_all.csv> <pscomppars_full.csv>
"""
import glob
import os
import shutil
import sys
import tempfile
import zipfile

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from firefly.curves import CurveSet

zpath, planet, ps_csv, full_csv = sys.argv[1:5]
folder = tempfile.mkdtemp()
zipfile.ZipFile(zpath).extractall(folder)
table = pd.read_csv(f'{folder}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
get = lambda k, d=None: float(np.atleast_1d(table.loc[k, 'Best'])[0]) if k in table.index else d
err = lambda k: float(np.atleast_1d(table.loc[k, 'Error'])[0])
P, T0, a0, i0, k0 = get('P'), get('t0'), get('a/r*'), get('inc'), get('rp/r*')
ecc, w, q0, q1 = get('ecc', 0.0), get('w', 90.0), get('q0'), get('q1')
u = [2 * np.sqrt(q0) * q1, np.sqrt(q0) * (1 - 2 * q1)]
full = pd.read_csv(full_csv).set_index('pl_name')
t14_min = float(full.loc[planet, 'pl_trandur']) * 60

ps = pd.read_csv(ps_csv)
ps = ps[ps.pl_name == planet]
pub = {}
for col, name in (('pl_ratror', 'Rp/R*'), ('pl_ratdor', 'a/R*'), ('pl_orbincl', 'i')):
    v = ps[col].dropna().values
    med = np.median(v)
    pub[name] = (med, 1.4826 * np.median(np.abs(v - med)), v.min(), v.max(), len(v))


def load(paths):
    out = []
    for f in paths:
        d = pd.read_csv(f)
        t = d.Time.values
        out.append((((t - T0) / P + 0.5) % 1 - 0.5, d.Flux.values, d['Flux_err'].values))
    return out


def fit(curves):
    sel = [c for c in curves if len(c[0]) > 50]

    def resid(x):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, x[0], x[1], min(x[2], 90.), ecc, w, u, 'quadratic'
        out = []
        for ph, f, e in sel:
            tau = ph * P
            m = batman.TransitModel(p, tau).light_curve(p)
            A = np.column_stack([m, m * tau, m * tau ** 2]) / e[:, None]
            c, *_ = np.linalg.lstsq(A, f / e, rcond=None)
            out.append(f / e - A @ c)
        return np.concatenate(out)
    r = least_squares(resid, [k0, a0, i0], x_scale=[1e-3, 0.05, 0.3], diff_step=1e-4, max_nfev=40)
    return r.x


capped = load(sorted(glob.glob(f'{folder}/{planet}/mastDownload/*/split_curve_*.csv')))
# the wide arm: the sector files cut again with the old window (window_phase=None keeps the 12 transit durations)
wide_paths = []
for n, csv in enumerate(sorted(c for c in glob.glob(f'{folder}/{planet}/mastDownload/*/*.csv') if 'split_curve' not in c)):
    sub = tempfile.mkdtemp()
    shutil.copy(csv, f'{sub}/sector.csv')
    cs = CurveSet(T0, P, t14_min, 0.25, 12, window_phase=None)
    cs.split(f'{sub}/sector.csv', 0)
    wide_paths += cs.paths
wide = load(wide_paths)
print(f'{planet}: {len(capped)} capped curves ({sum(len(c[0]) for c in capped)} points); {len(wide)} wide curves ({sum(len(c[0]) for c in wide)} points)')
off_capped, off_wide = fit(capped), fit(wide)
names = ['Rp/R*', 'a/R*', 'i']
real = [k0, a0, i0]
errs = [err('rp/r*'), err('a/r*'), err('inc')]
print(f"{'':8s} {'published median (spread; range; n)':44s} {'real capped':>14s} {'offline capped':>15s} {'offline wide':>13s}")
c1, c2, dist_c, dist_w = [], [], 0.0, 0.0
for j, name in enumerate(names):
    med, sp, lo, hi, n = pub[name]
    print(f'{name:8s} {med:9.5g} ({sp:.2g}; {lo:.5g} to {hi:.5g}; {n})'.ljust(53) + f'{real[j]:14.5g} {off_capped[j]:15.5g} {off_wide[j]:13.5g}')
    c1.append(abs(off_capped[j] - real[j]) <= 3 * errs[j])
    c2.append(not (lo <= off_wide[j] <= hi) or (lo <= real[j] <= hi))
    dist_c += abs(real[j] - med) / sp
    dist_w += abs(off_wide[j] - med) / sp
print(f'criterion 1 (offline capped within 3 errors of the real fit): {all(c1)}  {c1}')
print(f'criterion 2 (no harm: inside the published range when the wide arm is): {all(c2)}  {c2}')
verdict = 'improved' if dist_c < dist_w - 1 else 'worse' if dist_c > dist_w + 1 else 'no change (under 1 summed spread)'
print(f'criterion 3 (distance in published spreads, summed; capped {dist_c:.2f} against wide {dist_w:.2f}): {verdict}')
print(f'criterion 4 (the shallow planet): capped Rp/R* inside its published range: {pub["Rp/R*"][2] <= real[0] <= pub["Rp/R*"][3]}; '
      'error against the wide arm: see the runs (the offline arms give no errors)')
