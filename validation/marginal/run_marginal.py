"""
Fit one saved run's curves with the marginalised likelihood (ADR 0042) and print the posterior beside TransitFit's own result.

    python -I run_marginal.py <run zip> '<planet>' [--seed N] [--nlive 500] [--scale] [--profile] [--out file.json]
"""
import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import marginal as mg  # noqa: E402

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('zip')
    ap.add_argument('planet')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--nlive', type=int, default=500)
    ap.add_argument('--scale', action='store_true', help='sample one error scale shared by all curves')
    ap.add_argument('--profile', action='store_true', help='the profile likelihood instead of the marginal (for the comparison of ADR 0042 A)')
    ap.add_argument('--host-r', type=float, help="the star's radius in solar radii if the run's log.txt is not beside the zip")
    ap.add_argument('--out')
    a = ap.parse_args()
    curves, priors_csv, transitfit, host_r = mg.load_run(a.zip, a.planet)
    host_r = a.host_r or host_r
    if not host_r:
        sys.exit('The star radius is needed: pass --host-r (solar radii).')
    began = time.time()
    res = mg.fit(curves, priors_csv, host_r, nlive=a.nlive, seed=a.seed, free_scale=a.scale, profile=a.profile)
    res.update(seconds=round(time.time() - began, 1), seed=a.seed, nlive=a.nlive, transitfit=transitfit, planet=a.planet, zip=os.path.basename(a.zip))
    if a.out:
        json.dump(res, open(a.out, 'w'), indent=1)
    print(f"{a.planet}: {res['n_curves']} curves, {res['n_points']} points, {res['niter']} iterations, {res['ncall']} likelihood calls, {res['seconds']} s")
    keys = {'a/R*': 'a/r*', 'inc': 'inc', 'Rp/R*': 'rp/r*', 'P': 'P', 't0': 't0'}
    for name in res['names']:
        lo, mid, hi = res['quantiles'][name]
        tf = transitfit.get(keys.get(name, ''), None)
        print(f"  {name:6s} {mid:.6g} (+{hi - mid:.3g} / -{mid - lo:.3g})   max-L {res['max_likelihood'][name]:.6g}" + (f"   TransitFit {tf[0]:.6g} +- {tf[1][:8]}" if tf else ''))
    lo, mid, hi = res['b']
    print(f"  b      {mid:.3g} (+{hi - mid:.2g} / -{mid - lo:.2g});  share of the posterior with b above 1 + Rp/R*: {res['p_no_transit']:.3f}")
