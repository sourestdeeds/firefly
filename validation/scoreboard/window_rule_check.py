"""
Would capping the per-epoch window move any fit? An offline check on the saved baseline runs, no TransitFit (ADR 0037).

The rule: the half-width of the window is min(6 T14, max(0.15 P, 1.5 T14)), 6 T14 being the old one. For every run with a transit,
re-fit the run's own raw split curves with batman and a per-epoch quadratic (as window_refit.py, which reproduces TransitFit's own
answer for the full window) with the old window and with the capped one, and print the change against the fit's own error.
Use: python window_rule_check.py <folder of runs> [planet ...]    (runs are <folder>/<Planet>_1/firefly/folded/*.zip)
"""
import glob
import re
import sys
import tempfile
import zipfile

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

CAP, FLOOR = 0.15, 1.5


def one(zpath, planet):
    folder = tempfile.mkdtemp()
    zipfile.ZipFile(zpath).extractall(folder)
    t = pd.read_csv(f'{folder}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
    get = lambda k, d=None: float(np.atleast_1d(t.loc[k, 'Best'])[0]) if k in t.index else d
    err = lambda k: float(np.atleast_1d(t.loc[k, 'Error'])[0])
    P, T0, a0, inc0, k0, ecc, w, q0, q1 = get('P'), get('t0'), get('a/r*'), get('inc'), get('rp/r*'), get('ecc', 0.0), get('w', 90.0), get('q0'), get('q1')
    u = [2 * np.sqrt(q0) * q1, np.sqrt(q0) * (1 - 2 * q1)]
    b0 = a0 * np.cos(np.radians(inc0))
    if b0 > 1 + k0:
        return None                                              # a fit with no transit in it
    t14 = P / np.pi * np.arcsin(min(1.0, np.sqrt((1 + k0) ** 2 - b0 ** 2) / (a0 * np.sin(np.radians(inc0)))))   # days
    curves = []
    for f in sorted(glob.glob(f'{folder}/{planet}/mastDownload/*/split_curve_*.csv')):
        d = pd.read_csv(f)
        tt = d.Time.values
        curves.append((((tt - T0) / P + 0.5) % 1 - 0.5, d.Flux.values, d['Flux_err'].values))
    spans = [c[0].max() - c[0].min() for c in curves]
    old_half = min(0.5, float(np.median(spans)) / 2)             # what the run used (6 T14, or the whole orbit)
    new_half = min(old_half, max(CAP, FLOOR * t14 / P))        # t14 / P: the duration in phase units

    def fit(half):
        sel = [(ph[np.abs(ph) <= half], f[np.abs(ph) <= half], e[np.abs(ph) <= half]) for ph, f, e in curves]
        sel = [s for s in sel if len(s[0]) > 50]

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
        r = least_squares(resid, [k0, a0, inc0], x_scale=[1e-3, 0.05, 0.3], diff_step=1e-4, max_nfev=40)
        return r.x
    old = fit(old_half)
    new = old if new_half >= old_half - 1e-9 else fit(new_half)
    return dict(planet=planet, P=P, old_half=old_half, new_half=new_half, old=old, new=new, err=(err('rp/r*'), err('a/r*'), err('inc')),
                tf=(k0, a0, inc0))


if __name__ == '__main__':
    folder = sys.argv[1]
    only = set(sys.argv[2:])
    print('planet        P d   half-width old->new | Rp/R* old->new (d/err) | a/R* old->new (d/err) | i old->new (d/err)')
    for z in sorted(glob.glob(f'{folder}/*_1/firefly/folded/*.zip')):
        planet = re.sub(r'_1$', '', z.split('/')[-4]).replace('_', ' ')
        if only and planet not in only:
            continue
        try:
            r = one(z, planet)
        except Exception as e:                                   # a run whose layout differs: say so, go on
            print(f'{planet}: skipped ({type(e).__name__}: {e})')
            continue
        if r is None:
            print(f'{planet}: skipped (the fitted geometry has no transit)')
            continue
        o, n, e = r['old'], r['new'], r['err']
        print(f"{planet:12s} {r['P']:6.3f}  {r['old_half']:.3f}->{r['new_half']:.3f} | "
              f"{o[0]:.5f}->{n[0]:.5f} ({(n[0]-o[0])/e[0]:+.1f}) | {o[1]:.3f}->{n[1]:.3f} ({(n[1]-o[1])/e[1]:+.1f}) | "
              f"{o[2]:.2f}->{n[2]:.2f} ({(n[2]-o[2])/e[2]:+.1f})", flush=True)
