'''
ADR 0087: the two arms (a limb darkening multiplier of 1 and of 10) on the injections 192 to 287, read by the criteria of the ADR.

    python -I ld_score.py
'''
import csv
import glob
import io
import json
import os
import sys
import zipfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inject import GRADES, recovered                                           # noqa: E402

I = os.path.expanduser('~/DEV/firefly-runs/inject_1221')
SETS = {'first': range(192, 240), 'second': range(240, 288)}


def arm(m):
    rows = {}
    for n in range(192, 288):
        folder = f'{I}/ld_x{m}/{n:04d}'
        r = recovered(folder)
        truth = json.load(open(folder + '/truth.json'))
        r.update(s=truth['ld_offset'], u_true=truth['u'])
        for path in glob.glob(glob.escape(folder) + '/firefly*/folded/*.zip'):
            with zipfile.ZipFile(path) as z:
                name = [x for x in z.namelist() if x.endswith('output_parameters/Complete_results.csv')]
                if name:
                    table = list(csv.DictReader(io.StringIO(z.read(name[0]).decode())))
                    r['u_fit'] = [float(next(t['Best'] for t in table if t['Parameter'] == p)) for p in ('u0', 'u1')]
        rows[n] = r
    d = pd.DataFrame(rows).T
    for p in 'kab':
        d['z_' + p] = (d[p] - d['true_' + p]).astype(float) / d[p + '_err'].astype(float)
    d['valid'] = d.k.notna() & (d.grade != GRADES[0])
    d['bad'] = ~d.valid | (d[['z_k', 'z_a', 'z_b']].abs().max(axis=1) > 3)
    return d


def shares(d, p):
    z = d['z_' + p].abs()
    return (z < 1).mean(), (z < 2).mean()


def off(d, p):
    return float((d[p].astype(float) / d['true_' + p].astype(float) - 1).abs().median())


def main():
    one, ten = arm(1), arm(10)
    both = one.valid & ten.valid
    met = lambda x: 'met' if x else 'NOT MET'
    print(f'valid: multiplier 1 {one.valid.sum()} of 96, 10 {ten.valid.sum()} of 96, both {both.sum()}')
    print('\n| Both sets, valid in both | Rp/R* 1, 2 errors | a/R* | b |')
    for name, d in (('1', one[both]), ('10', ten[both])):
        print(f"| multiplier {name} | " + ' | '.join('{:.1%}, {:.1%}'.format(*shares(d, p)) for p in 'kab')
              + f" |  median distance Rp/R* {off(d, 'k'):.3%}, a/R* {off(d, 'a'):.3%}; median error of Rp/R* {(d.k_err / d.true_k).astype(float).median():.3%}; median z of Rp/R* {d.z_k.median():+.2f}")
    k1, k2 = shares(ten[ten.valid], 'k')
    print(f'\n1. with 10, {ten.valid.sum()} fits: within 1 {k1:.1%}, within 2 {k2:.1%}: {met(.58 <= k1 <= .78 and k2 >= .90)}')
    ok = []
    for name, numbers in SETS.items():
        m = both & both.index.isin(numbers)
        a, b = shares(one[m], 'k')[0], shares(ten[m], 'k')[0]
        ok.append(abs(b - .68) < abs(a - .68))
        print(f'2. {name} set, {m.sum()} fits: within 1 with 1 {a:.1%}, with 10 {b:.1%}: {met(ok[-1])}')
    print(f'2. {met(all(ok))}')
    third = []
    for p, label in (('a', 'a/R*'), ('b', 'b')):
        s1, s2 = shares(ten[ten.valid], p)
        third.append(.58 <= s1 <= .78 and s2 >= .90)
        print(f'3. {label} with 10: within 1 {s1:.1%}, within 2 {s2:.1%}: {met(third[-1])}')
    for p, label in (('k', 'Rp/R*'), ('a', 'a/R*')):
        ratio = off(ten[both], p) / off(one[both], p)
        third.append(ratio <= 1.05)
        print(f'3. median distance of {label}, 10 over 1: {ratio:.3f}: {met(third[-1])}')
    print(f'3. {met(all(third))}')
    print(f'4. no valid solution or over 3 errors off: {one.bad.sum()} with 1, {ten.bad.sum()} with 10: {met(ten.bad.sum() <= one.bad.sum())}')
    ratio = float((ten[both].k_err / one[both].k_err).astype(float).median()), float(ten[both].k_err.astype(float).median() / one[both].k_err.astype(float).median())
    print(f'5. median error of Rp/R*, 10 over 1: {ratio[1]:.2f} (median of the ratios {ratio[0]:.2f}): {met(ratio[1] <= 2)}')
    print('\nBy s, valid in both (Rp/R* within 1 error, median z):')
    for label, m in (('s below 1', one.s < 1), ('s above 1', one.s >= 1)):
        m = both & m
        print(f'  {label} ({m.sum()}): ' + '; '.join(f"{n}: {shares(d[m], 'k')[0]:.0%}, {d[m].z_k.median():+.2f}" for n, d in (('1', one), ('10', ten))))
    print('By star:')
    for star, g in one[both].groupby('star'):
        t = ten.loc[g.index]
        print(f"  {star:11s} {len(g):2d}: within 1 {shares(g, 'k')[0]:.0%} -> {shares(t, 'k')[0]:.0%}, median z {g.z_k.median():+.2f} -> {t.z_k.median():+.2f}")
    print('Fitted minus true limb darkening, median (u1, u2):')
    for name, d in (('1', one[both]), ('10', ten[both])):
        u = np.array([np.subtract(f, t) for f, t in zip(d.u_fit, d.u_true)])
        print(f'  multiplier {name}: {np.median(u[:, 0]):+.3f}, {np.median(u[:, 1]):+.3f}')


if __name__ == '__main__':
    main()
