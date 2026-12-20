"""
ADR 0042, criterion D: injection and recovery. Synthetic data on the real times and errors of a saved run's curves, a known planet, a random level and a random quadratic
baseline per curve, Gaussian noise at the stated errors; the marginalised fit of each, and how often the 68% interval contains the truth.

    python -I injection.py <run zip> '<planet>' --n 20 --out injection.json [--first 0] [--last N]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import marginal as mg  # noqa: E402

TRUTH = dict(rp=0.0173, a=4.48, inc=87.7, q0=0.34, q1=0.30)         # HD 3167 b near its published values (ps_all.csv medians) and a typical TESS limb darkening


def simulate(curves, P, t0, seed):
    rng = np.random.default_rng(1000 + seed)
    u = mg.q_to_u(TRUTH['q0'], TRUTH['q1'])
    out = []
    for t, f, e in curves:
        med = float(np.median(f))
        sig = np.asarray(e) / med
        tau = (((t - t0) / P + 0.5) % 1.0 - 0.5) * P
        m = mg.transit_flux(tau, P, TRUTH['rp'], TRUTH['a'], TRUTH['inc'], u)
        level = rng.uniform(0.97, 1.03)
        a1, a2 = rng.normal(0, 0.02), rng.normal(0, 0.1)
        flux = level * m + a1 * tau + a2 * tau ** 2 + sig * rng.normal(size=len(t))
        out.append((t, flux * med, sig * med))
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('zip')
    ap.add_argument('planet')
    ap.add_argument('--n', type=int, default=20)
    ap.add_argument('--first', type=int, default=0)
    ap.add_argument('--nlive', type=int, default=500)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    curves, priors_csv, transitfit, host_r = mg.load_run(a.zip, a.planet)
    P, t0 = transitfit['P'][0], transitfit['t0'][0]
    results = json.load(open(a.out)) if os.path.exists(a.out) else {}
    for k in range(a.first, a.n):
        if str(k) in results:
            continue
        sim = simulate(curves, P, t0, k)
        res = mg.fit(sim, priors_csv, host_r, nlive=a.nlive, seed=k + 1)
        results[str(k)] = {'quantiles': {n: res['quantiles'][n] for n in ('a/R*', 'inc', 'Rp/R*')}, 'max_likelihood': res['max_likelihood'], 'b': res['b'], 'ncall': res['ncall']}
        json.dump(results, open(a.out, 'w'), indent=1)
        print('sim', k, {n: round(res['quantiles'][n][1], 4) for n in ('a/R*', 'inc', 'Rp/R*')}, flush=True)
    keys = {'a/R*': TRUTH['a'], 'inc': TRUTH['inc'], 'Rp/R*': TRUTH['rp']}
    for name, truth in keys.items():
        q = np.array([results[k]['quantiles'][name] for k in results])
        inside = int(np.sum((q[:, 0] <= truth) & (truth <= q[:, 2])))
        z = (truth - q[:, 1]) / ((q[:, 2] - q[:, 0]) / 2)
        print(f'{name:6s} truth {truth}: inside the 68% interval in {inside} of {len(q)}; median (truth - median)/sigma {np.median(z):+.2f}')
