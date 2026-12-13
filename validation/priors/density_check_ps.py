"""
Does the stellar density predict the a/R* that independent papers fitted? (ADR 0027, offline; redoes density_check.py)

The first check compared Kepler's third law with the composite table's a/R*, which NASA computes from the same host mass and radius
(10 of the 14 scoreboard planets came out at exactly 1.000), so it said nothing. Here the targets are a/R* values that other
papers published (rows of `ps`), and three predictors of them are compared, all from the planet's default row or independent hosts:
  A  the a/R* of the default row (its a in AU over its stellar radius): what Firefly's prior is centred on now
  B  Kepler's third law from the default row's host mass and radius, and its period
  C  the same from the median of the other papers' host mass and radius (a different host reference than the default's)
A target row counts only if its reference differs from the default row's, and as 'independent' only if its a/R* is not
what NASA would compute from its own a and R* (the circular signature).
"""
import re
import sys
import numpy as np
import pandas as pd

G, MSUN, RSUN, AU, DAY = 6.674e-11, 1.98847e30, 6.957e8, 1.495978707e11, 86400.0
d = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else 'ps_host_2026-12-13.csv', low_memory=False)
text = lambda s: s.astype(str).str.extract(r'>([^<]+)</a>')[0].str.replace('&amp;', '&').str.replace('&scaron;', 's')
d['pl_ref'], d['st_ref'] = text(d.pl_refname), text(d.st_refname)
implied = lambda M, R, P: (G * M * MSUN * (P * DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / (R * RSUN)
d['own_density'] = implied(d.st_mass, d.st_rad, d.pl_orbper)
d['own_geometric'] = d.pl_orbsmax * AU / (d.st_rad * RSUN)

default = d[d.default_flag == 1].drop_duplicates('pl_name').set_index('pl_name')
rows = []
for name, t in d[d.pl_ratdor.notna() & (d.default_flag == 0)].groupby('pl_name'):
    if name not in default.index:
        continue
    D = default.loc[name]
    if not (D.st_mass > 0 and D.st_rad > 0 and D.pl_orbper > 0 and D.pl_orbsmax > 0):
        continue
    A = D.pl_orbsmax * AU / (D.st_rad * RSUN)
    B = implied(D.st_mass, D.st_rad, D.pl_orbper)
    others = d[(d.pl_name == name) & (d.st_ref != D.st_ref) & d.st_mass.gt(0) & d.st_rad.gt(0) & d.pl_orbper.gt(0)]
    C = np.nanmedian(implied(others.st_mass, others.st_rad, others.pl_orbper)) if len(others) else np.nan
    for _, r in t.iterrows():
        if r.pl_ref == D.pl_ref:
            continue
        circular = np.isfinite(r.own_geometric) and abs(r.own_geometric / r.pl_ratdor - 1) < 0.003
        rows.append(dict(pl_name=name, ref=r.pl_ref, target=r.pl_ratdor, A=A, B=B, C=C, circular=circular))
t = pd.DataFrame(rows)
print(len(d), 'rows of ps;', len(t), 'published a/R* values from a paper other than the default one,', t.pl_name.nunique(), 'planets;',
      int(t.circular.sum()), 'of them equal what NASA computes from the row\'s own a and R* (circular signature)')

def report(label, s):
    out = [f'{label}: {len(s)} pairs, {s.pl_name.nunique()} planets']
    for k, name in (('A', 'A default a/R*'), ('B', 'B density, default host'), ('C', 'C density, independent host')):
        x = s[s[k].notna()]
        e = np.abs(x[k] / x.target - 1)
        q = lambda p: np.percentile(e, p)
        out.append(f'  {name:28s} n={len(x):5d}  median {q(50)*100:5.1f}%  68% {q(68)*100:5.1f}%  90% {q(90)*100:5.1f}%  95% {q(95)*100:5.1f}%   median ratio {np.median(x[k]/x.target):.3f}')
    print('\n'.join(out))

report('\nall pairs', t)
ind = t[~t.circular]
report('\nnon-circular targets', ind)
report('\nnon-circular targets with a published a/R* of at least 3 papers other than the default (a planet counted once through its median)', ind[ind.groupby('pl_name').pl_name.transform('size') >= 3])
# one value per planet: the median of the independent targets, so that a much-published planet does not dominate
m = ind.groupby('pl_name').agg(target=('target', 'median'), A=('A', 'first'), B=('B', 'first'), C=('C', 'first'), n=('target', 'size')).reset_index()
report('\none value per planet (median of its non-circular targets)', m)
print('\nthe 14 scoreboard planets: published a/R* (median of non-circular other papers), then A, B, C and their ratio to it')
names = ['WASP-39 b', 'WASP-43 b', 'HAT-P-26 b', 'TrES-2 b', 'GJ 436 b', 'TrES-3 b', 'Kepler-7 b', 'KOI-94 d', '55 Cnc e', 'GJ 3470 b', 'WASP-18 b', 'KELT-11 b', 'WASP-4 b', 'WASP-127 b']
s = m.set_index('pl_name').reindex(names)
for k in 'ABC':
    s[k + '/t'] = s[k] / s.target
print(s.round(3).to_string())

print('\nShare of the non-circular targets that lie within a given distance of predictor A (the prior centre now); the current prior is a Gaussian of 20% of the value')
for label, s in (('all non-circular pairs', ind), ('one value per planet', m)):
    e = np.abs(s.A / s.target - 1)
    print(f'  {label}: ' + ', '.join(f'within {w}%: {100 * (e < w / 100).mean():.0f}%' for w in (5, 10, 15, 20, 30, 40, 60)))
big = m[m.target >= 3]
e = np.abs(big.A / big.target - 1)
print('  one value per planet, a/R* of at least 3: ' + ', '.join(f'within {w}%: {100 * (e < w / 100).mean():.0f}%' for w in (5, 10, 15, 20, 30, 40, 60)))
