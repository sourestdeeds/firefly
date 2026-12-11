"""Published-solution consensus per planet, from the NASA `ps` table (each row is one paper's solution). Not re-read from the papers."""
import re, numpy as np, pandas as pd
d = pd.read_csv('ps_targets.csv')
d['ref'] = d.pl_refname.str.extract(r'>([^<]+)</a>')[0]
PLANETS = ['WASP-39 b', 'WASP-43 b', 'HAT-P-26 b', 'TrES-2 b', 'GJ 436 b', 'TrES-3 b', 'Kepler-7 b', 'KOI-94 d', '55 Cnc e', 'GJ 3470 b',
           'WASP-18 b', 'KELT-11 b', 'WASP-4 b', 'WASP-127 b']
def robust(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) == 0: return (np.nan, np.nan, 0)
    med = np.median(v); mad = 1.4826 * np.median(np.abs(v - med))
    return (med, mad, len(v))
rows = []
for p in PLANETS:
    s = d[d.pl_name == p]
    out = {'planet': p, 'rows': len(s)}
    for col, name in (('pl_ratdor', 'a/R*'), ('pl_orbincl', 'inc'), ('pl_ratror', 'Rp/R*'), ('pl_orbper', 'P')):
        med, mad, n = robust(s[col])
        out[f'{name} n'] = n; out[f'{name} median'] = med; out[f'{name} spread'] = mad
        v = s[col].dropna()
        out[f'{name} min..max'] = f'{v.min():.5g}..{v.max():.5g}' if len(v) else ''
    rows.append(out)
t = pd.DataFrame(rows)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(t[['planet', 'rows', 'a/R* n', 'a/R* median', 'a/R* spread', 'a/R* min..max', 'inc n', 'inc median', 'inc spread', 'Rp/R* n', 'Rp/R* median', 'Rp/R* spread']].to_string(index=False, float_format=lambda x: f'{x:.4g}'))
t.to_csv('consensus_2026-12-11.csv', index=False)
