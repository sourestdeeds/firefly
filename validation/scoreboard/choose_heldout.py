"""Choose the held-out planets by rule from NASA's tables, before any Firefly fit (ADR 0023). Nothing here reads a fit."""
import pandas as pd, numpy as np
pc = pd.read_csv('pscomppars_full.csv'); ps = pd.read_csv('ps_all.csv')
EXCLUDE = {'WASP-39 b', 'WASP-43 b', 'HAT-P-26 b',          # the tuning set
           'HAT-P-17 b', 'HAT-P-18 b'}                       # used in the eccentricity tests (ADR 0020)
# published solutions per planet: rows of the multi-solution table that give a/R* or an inclination
sol = ps[ps.pl_ratdor.notna() | ps.pl_orbincl.notna()].groupby('pl_name').size().rename('solutions')
d = pc.join(sol, on='pl_name')
d['solutions'] = d['solutions'].fillna(0).astype(int)
d['ecc_sig'] = d.pl_orbeccen / d.pl_orbeccenerr1
d['k'] = d.pl_ratror
d['depth_pct'] = d.pl_trandep
base = d[d.tic_id.notna() & ~d.pl_name.isin(EXCLUDE) & d.sy_tmag.notna() & (d.sy_tmag <= 13.5) & (d.solutions >= 3)]
CATS = {
 'A quiet hot Jupiter, no TTV flag':    base[(base.ttv_flag == 0) & base.pl_orbper.between(1, 6) & (base.pl_radj > 0.8) & (base.sy_tmag <= 11)],
 'B detected eccentricity':             base[(base.pl_orbeccen > 0.1) & (base.ecc_sig > 10) & (base.pl_orbeccenlim == 0) & (base.sy_tmag <= 12)],
 'C grazing (b + Rp/R* > 1)':           base[(base.pl_imppar + base.k > 1) & (base.sy_tmag <= 12.5)],
 'D faint host (12 < Tmag <= 13.5)':    base[(base.sy_tmag > 12) & (base.pl_radj > 0.8)],
 'E long period (> 10 d)':              base[(base.pl_orbper > 10) & (base.pl_radj > 0.8) & (base.sy_tmag <= 12)],
 'F small planet (< 4 Earth radii)':    base[(base.pl_rade < 4) & (base.sy_tmag <= 10) & (base.pl_orbper < 15)],
 'G M-dwarf host (Teff < 3900 K)':      base[(base.st_teff < 3900) & (base.sy_tmag <= 13)],
 'H ultra-short period (< 1 d)':        base[(base.pl_orbper < 1) & (base.pl_radj > 0.8) & (base.sy_tmag <= 12)],
 'I puffy giant (< 0.5 g/cm3 est.)':    base[(base.pl_radj > 1.2) & (base.pl_bmassj < 0.4) & (base.sy_tmag <= 12)],
 'J TTV flag set':                      base[(base.ttv_flag == 1) & (base.sy_tmag <= 12.5)],
}
chosen = []
for name, pool in CATS.items():
    pool = pool.sort_values(['solutions', 'pl_name'], ascending=[False, True])
    print(f'\n== {name}: {len(pool)} candidates; top 4 by number of published solutions')
    print(pool[['pl_name', 'pl_orbper', 'sy_tmag', 'solutions', 'pl_orbeccen', 'pl_imppar', 'ttv_flag']].head(4).to_string(index=False))
    if len(pool):
        chosen.append((name, pool.iloc[0].pl_name))
print('\nCHOSEN BY RULE (top of each category, not already chosen):')
seen = set()
for name, planet in chosen:
    print(f'  {name:40} {planet}')

# ---- second pass: Firefly needs SPOC 120 s light curves from at least two TESS sectors ------------------
import json, sys, time
from pathlib import Path
from astroquery.mast import Observations
cache_file = Path('mast_tess_cache.json')
cache = json.loads(cache_file.read_text()) if cache_file.exists() else {}

def sectors(tic):
    if tic in cache:
        return cache[tic]
    for attempt in range(4):
        try:
            t = Observations.query_criteria(obs_collection='TESS', target_name=tic.replace('TIC ', ''), dataproduct_type='timeseries')
            break
        except Exception as e:
            time.sleep(5 * (attempt + 1)); t = None
    out = None
    if t is not None:
        t = t.to_pandas()
        t = t[t.obs_id.str.contains('s00') & ~t.obs_id.str.contains('fast')]
        out = sorted({int(o.split('-s')[1][:4]) for o in t.obs_id if '-s' in o}) if len(t) else []
    cache[tic] = out; cache_file.write_text(json.dumps(cache)); return out

final = []
print('\n\n=== with TESS 120 s data (MAST, queried now) ===')
for name, pool in CATS.items():
    pool = pool.sort_values(['solutions', 'pl_name'], ascending=[False, True])
    picked = None
    for _, r in pool.head(10).iterrows():
        sec = sectors(r.tic_id)
        if sec and len(sec) >= 2 and r.pl_name not in [p for _, p, _ in final]:
            picked = (name, r.pl_name, sec); break
    final.append(picked or (name, None, []))
    print(f'  {name:40} {picked[1] if picked else "NONE in the top 10":14} sectors: {picked[2] if picked else ""}')
json.dump([(n, p, s) for n, p, s in final], open('chosen_by_rule.json', 'w'), indent=1)
