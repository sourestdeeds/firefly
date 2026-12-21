"""ADR 0051, offline, second look: targets with an error of their own, each paper's value compared with the star in the two errors combined. python -I widths2.py ps_star.csv"""
import sys
import numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1], low_memory=False)
def law(m, r, P): return (6.674e-11 * m * 1.98847e30 * (P * 86400) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / (r * 6.957e8)
big = lambda x, y: x.abs().fillna(0).combine(y.abs().fillna(0), max)
s = d[d.default_flag == 1].drop_duplicates('pl_name').set_index('pl_name'); s = s[s.st_mass.gt(0) & s.st_rad.gt(0) & s.pl_orbper.gt(0)]
s['a'] = law(s.st_mass, s.st_rad, s.pl_orbper)
em, er = big(s.st_masserr1, s.st_masserr2) / s.st_mass, big(s.st_raderr1, s.st_raderr2) / s.st_rad
s['floor'] = np.hypot(np.maximum(em, .05) / 3, np.maximum(er, .042)); s['e'] = s.pl_orbeccen.fillna(0)
t = d[d.pl_ratdor.gt(0) & (d.default_flag == 0)].copy(); t['terr'] = big(t.pl_ratdorerr1, t.pl_ratdorerr2) / t.pl_ratdor
t['koi'] = t.pl_refname.str.contains('KOI Table', na=False)
t = t[~((t.pl_ratdor / law(t.st_mass, t.st_rad, t.pl_orbper) - 1).abs() < .003) & t.terr.gt(0)]
t = t.join(s[['a', 'floor', 'e']], on='pl_name', how='inner'); t['off'] = t.pl_ratdor / t.a - 1
def show(name, q, widen=1.):
    best = q.sort_values('terr').drop_duplicates('pl_name')              # one value a planet: the best measured
    w = widen * best.floor; z = (best.off / np.hypot(w, best.terr)).abs()
    print(f'  {name:58s} n={len(best):4d}  1: {(z < 1).mean():.2f}  2: {(z < 2).mean():.2f}  3: {(z < 3).mean():.2f}  median |off| {best.off.abs().median():.1%}')
c = t[t.e < .05]
show('all, e < 0.05', c); show('KOI tables left out', c[~c.koi])
for lim in (.05, .03): show(f'KOI out, a/R* measured to {lim:.0%}', c[~c.koi & (c.terr < lim)])
m = c[~c.koi & (c.terr < .05)]
show('  the same, 1.5 x', m, 1.5); show('  the same, 2 x', m, 2.); show('  the same, deep (Rp/R* > 0.08)', m[m.pl_ratror > .08]); show('  the same, deep, star good to 6%', m[(m.pl_ratror > .08) & (m.floor < .06)])
x = m.sort_values('terr').drop_duplicates('pl_name'); x = x[(x.off / np.hypot(x.floor, x.terr)).abs() > 3]
print(len(x), 'beyond 3:'); print(x[['pl_name', 'pl_ratror', 'pl_ratdor', 'terr', 'a', 'floor', 'off']].round(3).head(25).to_string(index=False))
