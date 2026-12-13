"""Which candidates have TESS SPOC time series from sector 100 on, and when (ADR 0025, step 2)."""
import json, re, time
from pathlib import Path
import numpy as np, pandas as pd
from astroquery.mast import Observations
m = pd.read_csv('match_2026-12-12.csv')
cand = m[(m.sigma > 3) & (m.gap_min.abs() > 5) & m.tic.notna() & (m.tmag < 13)]
cache = Path('sectors_cache.json'); c = json.loads(cache.read_text()) if cache.exists() else {}
for _, r in cand.iterrows():
    if r.tic in c: continue
    for attempt in range(4):
        try:
            t = Observations.query_criteria(obs_collection='TESS', target_name=r.tic.replace('TIC ', ''), dataproduct_type='timeseries').to_pandas()
            break
        except Exception:
            t = None; time.sleep(5 * (attempt + 1))
    out = []
    if t is not None and len(t):
        t = t[t.obs_id.str.contains('s00') & ~t.obs_id.str.contains('fast')]
        for _, o in t.iterrows():
            sec = int(o.obs_id.split('-s')[1][:4])
            out.append((sec, float(o.t_min) + 2400000.5, float(o.t_max) + 2400000.5))
    c[r.tic] = sorted(set(out)); cache.write_text(json.dumps(c))
print('queried', len(c))
