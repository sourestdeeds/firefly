"""
Does the width of the per-epoch window change a TESS-only fit? An offline check on a saved run, with no TransitFit (ADR 0031).

Firefly cuts each transit out of a sector with TransitFit's split_lightcurve_file: data within t0 +- 0.5 * t14 * window
(window = 12 by default, t14 the archive duration), so +-6 transit durations. For a short period that is the whole orbit: the
curve then holds the secondary eclipse and the phase curve, which the per-epoch quadratic cannot follow. This re-fits the run's
own raw split curves with batman (quadratic limb darkening and e, w fixed at the run's fitted values, t0 and P as fitted) and a
per-epoch quadratic baseline (solved linearly), the geometry free, for several window half-widths in orbital phase.
With the full window it reproduces TransitFit's own answer; that is the check that the re-fit is the same model.

Use: python window_refit.py <zip of a folded run> <planet name as in the zip, e.g. 'WASP-18 b'> [half-widths ...]
"""
import glob
import io
import os
import sys
import tempfile
import zipfile

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

zpath, planet = sys.argv[1], sys.argv[2]
halves = [float(h) for h in sys.argv[3:]] or [0.5, 0.30, 0.15, 0.10]
folder = tempfile.mkdtemp()
zipfile.ZipFile(zpath).extractall(folder)
table = pd.read_csv(f'{folder}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
get = lambda k, default=None: float(np.atleast_1d(table.loc[k, 'Best'])[0]) if k in table.index else default
P, T0, a0, inc0, k0 = get('P'), get('t0'), get('a/r*'), get('inc'), get('rp/r*')
ecc, w = get('ecc', 0.0), get('w', 90.0)
q0, q1 = get('q0'), get('q1')
u1, u2 = 2 * np.sqrt(q0) * q1, np.sqrt(q0) * (1 - 2 * q1)
curves = []
for f in sorted(glob.glob(f'{folder}/{planet}/mastDownload/*/split_curve_*.csv')):
    d = pd.read_csv(f)
    t = d.Time.values
    curves.append((((t - T0) / P + 0.5) % 1 - 0.5, d.Flux.values, d['Flux_err'].values))
print(f'{planet}: {len(curves)} curves, {sum(len(c[0]) for c in curves)} points, P {P:.6f}')
print(f'TransitFit: Rp/R* {k0:.5f}  a/R* {a0:.3f}  i {inc0:.2f}  b {a0 * np.cos(np.radians(inc0)):.3f}')


def fit(half):
    sel = []
    for ph, f, e in curves:
        m = np.abs(ph) <= half
        if m.sum() > 50:
            sel.append((ph[m], f[m], e[m]))

    def params(k, a, inc):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc = 0., P, k, a, min(inc, 90.)
        p.ecc, p.w, p.u, p.limb_dark = ecc, w, [u1, u2], 'quadratic'
        return p

    def resid(x):
        p = params(*x)
        out = []
        for ph, f, e in sel:
            tau = ph * P
            model = batman.TransitModel(p, tau).light_curve(p)
            A = np.column_stack([model, model * tau, model * tau ** 2]) / e[:, None]
            c, *_ = np.linalg.lstsq(A, f / e, rcond=None)
            out.append(f / e - A @ c)
        return np.concatenate(out)
    r = least_squares(resid, [k0, a0, inc0], x_scale=[1e-3, 0.05, 0.3], diff_step=1e-4, max_nfev=40)
    k, a, inc = r.x
    return k, a, inc, a * np.cos(np.radians(inc)), np.sum(r.fun ** 2) / (len(r.fun) - 3), len(r.fun)


print('half-width (phase)   Rp/R*     a/R*     i      b    reduced chi2      N')
for h in halves:
    k, a, inc, b, rc, n = fit(h)
    print(f'{h:>10.2f}      {k:.5f}  {a:7.3f}  {inc:6.2f}  {b:5.3f}   {rc:7.3f}   {n:8d}', flush=True)
