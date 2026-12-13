"""If the archive's default inclination is the centre of the prior, how far from it do other published solutions of the planet fall? (ADR 0026)"""
import numpy as np, pandas as pd
d = pd.read_csv('ps_errs.csv'); d['ref'] = d.pl_refname.str.extract(r'>([^<]+)</a>')[0]
d = d[d.pl_orbincl.notna() & (d.pl_orbincl <= 90)].copy()
d['err'] = d[['pl_orbinclerr1', 'pl_orbinclerr2']].abs().max(axis=1)
# one row per distinct (planet, value): a paper's value repeated in several rows counts once
d = d.assign(v=d.pl_orbincl.round(2)).sort_values('default_flag', ascending=False).drop_duplicates(['pl_name', 'v'])
cen = d[d.default_flag == 1].drop_duplicates('pl_name').set_index('pl_name')
rows = []
for name, s in d.groupby('pl_name'):
    if name not in cen.index: continue
    c = cen.loc[name]
    for _, r in s.iterrows():
        if r.v != round(c.pl_orbincl, 2):
            rows.append((name, c.pl_orbincl, c.err, r.pl_orbincl, r.err))
x = pd.DataFrame(rows, columns=['planet', 'centre', 'centre_err', 'other', 'other_err'])
x['diff'] = (x.other - x.centre).abs()
planets = x.groupby('planet').size()
print(len(x), 'pairs (default solution vs a distinct other solution) for', x.planet.nunique(), 'planets;', int((planets >= 2).sum()), 'planets have two or more others')
print('\n|other - default| in degrees, by the default inclination')
out = []
for lo, hi in [(0, 80), (80, 85), (85, 88), (88, 89.5), (89.5, 90.01)]:
    s = x[(x.centre >= lo) & (x.centre < hi)]
    if len(s): out.append(dict(bin=f'{lo}-{min(hi, 90)}', pairs=len(s), median=s['diff'].median(), p68=s['diff'].quantile(.68), p90=s['diff'].quantile(.9), p95=s['diff'].quantile(.95), p99=s['diff'].quantile(.99)))
print(pd.DataFrame(out).round(2).to_string(index=False))
print('all: median %.2f, 68%% %.2f, 90%% %.2f, 95%% %.2f, 99%% %.2f' % tuple(x['diff'].quantile(q) for q in (.5, .68, .9, .95, .99)))
# in units of the centre's stated error
w = x[x.centre_err > 0].copy(); w['z'] = w['diff'] / w.centre_err
print(f"\nin units of the default solution's stated error ({len(w)} pairs): median {w.z.median():.2f}, 68% {w.z.quantile(.68):.1f}, 95% {w.z.quantile(.95):.1f}; share within 1/2/3 sigma {(w.z < 1).mean():.2f} {(w.z < 2).mean():.2f} {(w.z < 3).mean():.2f}")
# candidate rules: width = max(k * stated error, floor); the coverage of other solutions inside +- width
for floor in (0.5, 1.0, 2.0, 3.0):
    for k in (1, 3):
        wd = np.maximum(k * w.centre_err, floor)
        print(f'  width = max({k} x error, {floor} deg): contains {(w["diff"] <= wd).mean():.1%} of the other solutions; median width {wd.median():.2f} deg')
print(f"  the current prior (Gaussian, 20% of the value, {0.2 * x.centre.median():.1f} deg) contains {(x['diff'] <= 0.2 * x.centre).mean():.1%} within one sigma")
