"""
Is the cap close to what a published paper did? Three windows on the saved baseline runs, offline, no TransitFit (ADR 0037).

The old window (6 T14 each side), the cap (min(old, max(0.15 P, 1.5 T14))) and the paper's: Hayes et al. (arXiv:2103.12139, Sec. 4, the
TESS fits of WASP-91 b and WASP-126 b) discard data more than 2.5 T14 from the predicted mid-transit, T14 from their Eq. 27
(circular orbit, 90 degrees: T14 = (Rp + R*) P / (pi a), so T14 / P = (1 + k) / (pi a/R*)). The re-fit is as in window_rule_check.py.
Use: python window_paper_compare.py <folder of runs> [planet ...]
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
PAPER = 2.5      # Hayes et al. (arXiv:2103.12139): data more than 2.5 T14 from the predicted mid-transit are discarded; T14 from their Eq. 27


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
    paper_half = min(old_half, PAPER * (1 + k0) / (np.pi * a0))   # Eq. 27 of the paper, in phase units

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
    paper = old if paper_half >= old_half - 1e-9 else (new if abs(paper_half - new_half) < 1e-9 else fit(paper_half))
    return dict(planet=planet, P=P, old_half=old_half, new_half=new_half, paper_half=paper_half, old=old, new=new, paper=paper,
                err=(err('rp/r*'), err('a/r*'), err('inc')), tf=(k0, a0, inc0))


CONSENSUS = '/Users/scharles/DEV/firefly-runs/scoreboard/consensus_2026-12-11.csv'    # the published median and robust spread per planet


def distance(values, row):
    '''Summed distance of (Rp/R*, a/R*, i) from the published medians, in published spreads (a spread of 0 or NaN is skipped).'''
    total = 0.0
    for v, (m, sp) in zip(values, (('Rp/R* median', 'Rp/R* spread'), ('a/R* median', 'a/R* spread'), ('inc median', 'inc spread'))):
        if np.isfinite(row[sp]) and row[sp] > 0:
            total += abs(v - row[m]) / row[sp]
    return total


if __name__ == '__main__':
    consensus = pd.read_csv(CONSENSUS).set_index('planet')
    folder = sys.argv[1]
    only = set(sys.argv[2:])
    print('half-width in orbits: old / cap / paper;  change from the old window in units of the fit error (Rp/R*, a/R*, i): cap | paper')
    for z in sorted(glob.glob(f'{folder}/*_1/firefly/folded/*.zip')):
        planet = re.sub(r'_1$', '', z.split('/')[-4]).replace('_', ' ')
        if only and planet not in only:
            continue
        try:
            r = one(z, planet)
        except Exception as e:
            print(f'{planet}: skipped ({type(e).__name__}: {e})')
            continue
        if r is None:
            print(f'{planet}: skipped (the fitted geometry has no transit)')
            continue
        o, n, pp, e = r['old'], r['new'], r['paper'], r['err']
        ch = lambda x: ' '.join(f'{(x[j] - o[j]) / e[j]:+6.1f}' for j in range(3))
        d = [distance(x, consensus.loc[planet]) for x in (o, n, pp)]
        print(f"{planet:11s} {r['old_half']:.3f} {r['new_half']:.3f} {r['paper_half']:.3f} | cap {ch(n)} | paper {ch(pp)} | Rp/R* old {o[0]:.5f} cap {n[0]:.5f} paper {pp[0]:.5f} | distance from published, in spreads: old {d[0]:.1f} cap {d[1]:.1f} paper {d[2]:.1f}", flush=True)
