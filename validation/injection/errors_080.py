"""The errors of 0.80.0 on 96 injections (0 to 47 and 96 to 143), beside those of 0.69.2 on the same ones, by the medians.    python -I errors_080.py"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inject import recovered                                                  # noqa: E402
from reported import LABEL, medians                                           # noqa: E402

R = os.path.expanduser('~/DEV/firefly-runs/')
NUMBERS = [*range(48), *range(96, 144)]
new = medians(R + 'guided_fits/inject_0').set_index('number')
old = pd.concat([medians(R + 'inject_1221/default'), medians(R + 'inject_1221/fresh')]).set_index('number')
whole = old
old = old.loc[NUMBERS]
assert len(new) == len(old) == 96 and np.allclose(new.loc[NUMBERS].true_k, old.true_k) and (new.loc[NUMBERS].star == old.star).all()
new = new.loc[NUMBERS]


def show(title, d):
    good = d[d.grade != 'no valid solution']
    print(f'{title}: {len(good)} valid of {len(d)}; over 3 errors off in any {(good[["z_k", "z_a", "z_b"]].abs().max(axis=1) > 3).sum()}')
    for p in 'kab':
        z = good[f'z_{p}']
        print(f'   {LABEL[p]:6s} within 1 {(z.abs() < 1).mean():.1%}, 2 {(z.abs() < 2).mean():.1%}; too small by {z.abs().quantile(.683):.2f}; median z {z.median():+.2f}')


show('0.69.2, all 192 (ADR 0050 had 58.1%, 89.0% for Rp/R*)', whole)
for name, s in (('both sets', NUMBERS), ('first', NUMBERS[:48]), ('second', NUMBERS[48:])):
    show(f'\n0.69.2, {name}', old.loc[s])
    show(f'0.80.0, {name}', new.loc[s])
ok = (old.grade != 'no valid solution') & (new.grade != 'no valid solution')
a, b = old[ok], new[ok]
print(f'\nOn the {ok.sum()} valid in both, 0.80.0 against 0.69.2:')
for p in 'kab':
    d0, d1 = (a[p] - a[f'true_{p}']).abs(), (b[p] - b[f'true_{p}']).abs()
    i0, i1 = a[f'z_{p}'].abs() < 1, b[f'z_{p}'].abs() < 1
    print(f'   {LABEL[p]:6s} errors {(b[f"e_{p}"] / a[f"e_{p}"]).median():.2f} times as large; median distance from the truth {d1.median() / d0.median():.2f} times; came within 1 error {(i1 & ~i0).sum()}, left {(i0 & ~i1).sum()}')
t = pd.DataFrame({'0.69.2': a.groupby('star').z_k.apply(lambda z: (z.abs() < 1).mean()), '0.80.0': b.groupby('star').z_k.apply(lambda z: (z.abs() < 1).mean()), 'median z': b.groupby('star').z_k.median()})
print('\nRp/R* within 1 error, by star (12 each)\n' + t.round(2).to_string())
rng, stars = np.random.default_rng(1), np.unique(b.star)
w, s = (b.z_k.abs() < 1).to_numpy(), b.star.to_numpy()
print('\nRp/R* within 1 error with the stars drawn again, 95%:', np.percentile([np.mean(np.concatenate([w[s == c] for c in rng.choice(stars, len(stars))])) for _ in range(4000)], [2.5, 97.5]).round(3))
rows = pd.DataFrame([recovered(f'{R}guided_fits/inject_0/{n:04d}') for n in NUMBERS])
print('By TransitFit\'s best sample, 0.80.0: ' + ', '.join(f"{LABEL[p]} within 1 {((rows[p] - rows['true_' + p]).abs() < rows[p + '_err']).mean():.1%}" for p in 'kab'))
