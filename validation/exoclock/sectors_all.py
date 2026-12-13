"""TESS time-series sectors for every forward candidate (ADR 0025). MAST queries only, cached."""
import json, time
from pathlib import Path
import pandas as pd
from astroquery.mast import Observations
cand = pd.read_csv('forward_candidates.csv')
cache = Path('sectors_cache.json'); c = json.loads(cache.read_text()) if cache.exists() else {}
todo = [t for t in cand.tic.unique() if t not in c]
print(len(cand), 'candidates;', len(todo), 'TIC ids to query', flush=True)
for i, tic in enumerate(todo):
    t = None
    for attempt in range(4):
        try:
            t = Observations.query_criteria(obs_collection='TESS', target_name=tic.replace('TIC ', ''), dataproduct_type='timeseries').to_pandas(); break
        except Exception:
            time.sleep(5 * (attempt + 1))
    out = []
    if t is not None and len(t):
        t = t[t.obs_id.str.contains('s00') & ~t.obs_id.str.contains('fast')]
        for _, o in t.iterrows():
            out.append((int(o.obs_id.split('-s')[1][:4]), float(o.t_min) + 2400000.5, float(o.t_max) + 2400000.5, o.obs_id))
    c[tic] = sorted(set(out)); cache.write_text(json.dumps(c))
    if i % 25 == 0: print(i, 'of', len(todo), flush=True)
print('done', len(c), flush=True)
