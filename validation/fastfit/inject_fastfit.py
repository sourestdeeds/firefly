"""
ADR 0045, a first look at criterion K for the fast fit alone: injection and recovery on the real times and errors of a saved run's curves. A planet with the published
median geometry is injected with a random level (+-3%) and a random quadratic baseline per curve and noise at the stated errors; the fast fit is run on each data set.
Reports how often the truth lies within 1 sigma of the fit, within the prior the fit would set (5 sigma), and how often the fit is trusted.

    python -I inject_fastfit.py --n 20 --out inject_fastfit.json
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_fastfit as rf  # noqa: E402
from firefly.analysis import fast_fit as ff  # noqa: E402
import marginal as mg  # noqa: E402


def simulate(curves, P, t0, truth, u, seed):
    rng = np.random.default_rng(5000 + seed)
    out = []
    for t, f, e in curves:
        med = float(np.median(f))
        sig = np.asarray(e) / med
        tau = (((t - t0) / P + 0.5) % 1.0 - 0.5) * P
        b = truth['a'] * np.cos(np.radians(truth['inc']))
        m = mg.transit_flux(tau, P, truth['rp'], truth['a'], truth['inc'], u)
        flux = rng.uniform(0.97, 1.03) * m + rng.normal(0, 0.02) * tau + rng.normal(0, 0.1) * tau ** 2 + sig * rng.normal(size=len(t))
        out.append((t, flux * med, sig * med))
    return out


def main(n, out):
    import pandas as pd
    results = {}
    for planet in ('WASP-43 b', 'WASP-4 b', 'KELT-11 b', '55 Cnc e', 'WASP-127 b'):
        curves, epochs, work, host_r = rf.load(planet, rf.PLANETS[planet])
        pr = pd.read_csv(f'{work}/{planet}/{planet} Priors.csv').set_index('Parameter')
        P, t0 = float(pr.loc['P', 'Input_A']), float(pr.loc['t0', 'Input_A'])
        a_arch = float(pr.loc['a', 'Input_A']) * mg.R_SUN_PER_AU / host_r
        a_width = float(pr.loc['a', 'Input_B']) * mg.R_SUN_PER_AU / host_r
        inc_arch, inc_width = float(pr.loc['inc', 'Input_A']), float(pr.loc['inc', 'Input_B'])
        rp_row = pr.loc[pr.index == 'rp'].iloc[0]
        pub = rf.published(planet)
        truth = dict(rp=pub['rp'][0], a=pub['a'][0], inc=pub['inc'][0])
        tf = rf.transitfit_values(work, planet)
        u = mg.q_to_u(tf['q0'], tf['q1'])
        rows = []
        for k in range(n):
            sim = simulate(curves, P, t0, truth, u, k)
            fold = ff.Fold(sim, P, t0, u)
            r = ff.fit_folded(fold, a_arch, 0.5 * (float(rp_row['Input_A']) + float(rp_row['Input_B'])))
            ok, reasons = ff.trust(r, a_arch, a_width, inc_arch, inc_width)
            b = r['modes'][0]
            prior = ff.proposed_prior(b, a_arch, a_width, inc_arch, inc_width)
            rows.append(dict(trusted=ok, a=b['a'], a_err=b['a_err'], inc=b['inc'], inc_err=b['inc_err'], rp=b['rp'], rp_err=b['rp_err'], modes=len(r['modes']),
                             a_in_prior=abs(truth['a'] - prior['a'][0]) <= prior['a'][1], inc_in_prior=abs(truth['inc'] - prior['inc'][0]) <= prior['inc'][1]))
        arr = lambda key: np.array([r[key] for r in rows])
        summary = dict(truth=truth, trusted=int(arr('trusted').sum()), modes_gt1=int((arr('modes') > 1).sum()),
                       a_within_1sigma=int((abs(arr('a') - truth['a']) <= arr('a_err')).sum()), inc_within_1sigma=int((abs(arr('inc') - truth['inc']) <= arr('inc_err')).sum()),
                       rp_within_1sigma=int((abs(arr('rp') - truth['rp']) <= arr('rp_err')).sum()),
                       a_in_prior=int(arr('a_in_prior').sum()), inc_in_prior=int(arr('inc_in_prior').sum()),
                       median_z_a=float(np.median((truth['a'] - arr('a')) / arr('a_err'))), median_z_inc=float(np.median((truth['inc'] - arr('inc')) / arr('inc_err'))))
        results[planet] = dict(summary=summary, rows=rows)
        print(planet, summary, flush=True)
        json.dump(results, open(out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=20)
    ap.add_argument('--out', default='inject_fastfit.json')
    a = ap.parse_args()
    main(a.n, a.out)
