'''
ADR 0089: score juliet's arms W and G against the truth, beside Firefly's fits of the same injections.

    python -I score.py          (with Firefly's environment: it reads the earlier runs with validation/injection/inject.py)
'''
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'injection'))
from inject import recovered                                                  # noqa: E402

RUNS = os.path.expanduser('~/DEV/firefly-runs')
SETS = {'first (0 to 95)': range(96), 'second (96 to 191)': range(96, 192)}


def rows(number):
    '''Firefly's, W's and G's result of one injection, or None unless all three have a transit.'''
    firefly = recovered(f"{RUNS}/inject_1221/{'default' if number < 96 else 'fresh'}/{number:04d}")
    found = {'Firefly': firefly if firefly and 'k' in firefly else None}
    for arm in 'WG':
        path = f'{RUNS}/juliet_1231/{arm}/{number:04d}/result.json'
        found[arm] = json.load(open(path)) if os.path.exists(path) else None
    bad = [a for a, r in found.items() if r is None or r['b'] > 1 + r['k'] or not np.isfinite(r['k_err'])]
    return (None, bad) if bad else (found, bad)


def main():
    for name, numbers in SETS.items():
        kept, left = [], {}
        for n in numbers:
            found, bad = rows(n)
            if found:
                kept.append(found)
            else:
                left[n] = bad
        print(f'\n{name}: {len(kept)} injections with a transit in all three; left out: {left}')
        stars = [k['Firefly']['star'] for k in kept]
        for arm in ('Firefly', 'W', 'G'):
            d = pd.DataFrame([k[arm] for k in kept])
            d['star'] = stars
            for p in 'kab':
                d['z_' + p] = (d[p] - d['true_' + p]) / d[p + '_err']
            away = sum(abs((s.z_k.abs() < 1).mean() - 0.68) for _, s in d.groupby('star'))
            print(f"  {arm:8s} Rp/R* within 1 {(d.z_k.abs() < 1).mean():.1%}, within 2 {(d.z_k.abs() < 2).mean():.1%}, median z {d.z_k.median():+.2f}, "
                  f"median |fitted/true-1| {(d.k / d.true_k - 1).abs().median():.3%}, median error {(d.k_err / d.true_k).median():.3%}, sum over stars {away:.2f}")
            print(f"           a/R* {(d.z_a.abs() < 1).mean():.1%}, {(d.z_a.abs() < 2).mean():.1%};  b {(d.z_b.abs() < 1).mean():.1%}, {(d.z_b.abs() < 2).mean():.1%}")
            print('           by star, Rp/R* within 1: ' + ', '.join(f"{s} {(g.z_k.abs() < 1).mean():.0%}" for s, g in d.groupby('star')))


if __name__ == '__main__':
    main()
