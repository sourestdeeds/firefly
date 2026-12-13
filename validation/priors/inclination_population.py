"""
How wide should the prior on the inclination be? A population answer from NASA's multi-solution table (ADR 0026).

Each planet has several published solutions (rows of `ps`, one per paper). Where independent solutions of the same planet
disagree gives the width a prior needs to contain the truth that a paper could have found; where a solution's stated
error is much smaller than that, the error is too small to use alone. Nothing here reads a Firefly fit.
"""
import numpy as np
import pandas as pd

d = pd.read_csv('ps_errs.csv')
d['ref'] = d.pl_refname.str.extract(r'>([^<]+)</a>')[0]
inc = d[d.pl_orbincl.notna() & (d.pl_orbincl <= 90)].copy()
inc['err'] = inc[['pl_orbinclerr1', 'pl_orbinclerr2']].abs().max(axis=1)
print(len(d), 'solution rows;', len(inc), 'with an inclination;', inc.pl_name.nunique(), 'planets')

g = inc.groupby('pl_name')
n = g.size()
many = n[n >= 3].index
sub = inc[inc.pl_name.isin(many)]
med = sub.groupby('pl_name').pl_orbincl.median()
mad = sub.groupby('pl_name').pl_orbincl.agg(lambda x: 1.4826 * np.median(np.abs(x - np.median(x))))
rng = sub.groupby('pl_name').pl_orbincl.agg(lambda x: x.max() - x.min())
t = pd.DataFrame({'median': med, 'mad': mad, 'range': rng, 'n': n[many]})
print(f'\n{len(t)} planets with at least 3 published inclinations')
bins = [(0, 80), (80, 85), (85, 88), (88, 89.5), (89.5, 90.01)]
rows = []
for lo, hi in bins:
    s = t[(t['median'] >= lo) & (t['median'] < hi)]
    if len(s):
        rows.append(dict(bin=f'{lo}-{min(hi, 90)}', planets=len(s), median_scatter=s.mad.median(), p75=s.mad.quantile(.75), p90=s.mad.quantile(.90), p95=s.mad.quantile(.95), median_range=s.range.median(), p90_range=s.range.quantile(.9)))
print(pd.DataFrame(rows).round(2).to_string(index=False))
print('\nall planets with at least 3 solutions: scatter (1.4826 x MAD) median %.2f, 75%% %.2f, 90%% %.2f, 95%% %.2f deg' % tuple(t.mad.quantile(q) for q in (.5, .75, .9, .95)))

# is a solution's stated error honest? compare each solution with the median of the OTHER solutions of the planet
rows = []
for name, s in sub.groupby('pl_name'):
    for i, r in s.iterrows():
        others = s.drop(i).pl_orbincl
        if len(others) >= 2 and r.err > 0:
            rows.append((name, r.pl_orbincl - others.median(), r.err, np.median(np.abs(others - others.median())) * 1.4826))
z = pd.DataFrame(rows, columns=['planet', 'diff', 'err', 'others_scatter'])
z['z'] = z['diff'] / z.err
print(f"\nsolutions with a stated error: {len(z)}; |difference from the other solutions| / stated error: median {z.z.abs().median():.2f}, rms {np.sqrt((z.z ** 2).mean()):.1f}, within 1/2/3 sigma {(z.z.abs() < 1).mean():.2f} {(z.z.abs() < 2).mean():.2f} {(z.z.abs() < 3).mean():.2f}")
tiny = z[z.err < 0.1]; print(f'  solutions whose stated error is under 0.1 deg: {len(tiny)}; their median |difference| from the others is {tiny["diff"].abs().median():.2f} deg')

# what the current prior is: Gaussian, 20% of the value (88.6 +- 17.7 for HAT-P-26 b), not truncated
cur = 0.2 * t['median']
print(f'\ncurrent prior width (20% of the value): median {cur.median():.1f} deg; the 95th percentile of real scatter is {t.mad.quantile(.95):.2f} deg: the prior is {cur.median() / t.mad.quantile(.95):.0f}x wider')

# the geometric bound: b = a cos i / R* <= 1 + k, so i >= arccos((1 + k) / (a / R*))
g2 = d[d.pl_ratdor.notna() & d.pl_ratror.notna() & d.pl_orbincl.notna() & (d.pl_orbincl <= 90) & (d.pl_ratdor > 1.5)].copy()
g2['imin'] = np.degrees(np.arccos(np.clip((1 + g2.pl_ratror) / g2.pl_ratdor, -1, 1)))
viol = g2[g2.pl_orbincl < g2.imin - 0.05]
print(f'\ngeometric bound i >= arccos((1+k)/(a/R*)): {len(g2)} solutions with i, a/R* and Rp/R*; {len(viol)} ({len(viol) / len(g2):.1%}) lie below it by more than 0.05 deg (inconsistent solutions)')
print('  the bound against the published inclination: median gap (i - i_min) %.1f deg, 10%% %.1f, 90%% %.1f' % tuple((g2.pl_orbincl - g2.imin).quantile(q) for q in (.5, .1, .9)))
print('  planets for which the bound alone excludes more than half of the current prior [88-17.7, 90]: share with i_min > 80 deg: %.0f%%' % (100 * (g2.imin > 80).mean()))
t.to_csv('inclination_scatter_by_planet.csv')
