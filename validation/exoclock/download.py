"""Download the SPOC 120 s light curve of every (target, sector) in tasks.csv (ADR 0025). Cached; resumable; logs every failure."""
import sys, time
from pathlib import Path
import pandas as pd
from astroquery.mast import Observations
t = pd.read_csv('tasks.csv')
files = t[['obs_id']].drop_duplicates().obs_id.tolist()
shard, nshards = int(sys.argv[1]), int(sys.argv[2])
files = files[shard::nshards]
out = Path('lc')
print(len(files), 'sector files in this shard', flush=True)
failed = 0
for i, oid in enumerate(files):
    if (out / f'{oid}_lc.fits').exists():
        continue
    ok = False
    for attempt in range(6):
        try:
            obs = Observations.query_criteria(obs_id=oid, obs_collection='TESS')
            prods = Observations.get_product_list(obs)
            prods = prods[[str(x).endswith('_lc.fits') and 'fast' not in str(x) for x in prods['productFilename']]]
            if len(prods) == 0:
                print('NO LC PRODUCT', oid, flush=True); break
            res = Observations.download_products(prods[:1], download_dir=str(out / f'_dl{shard}'), mrp_only=False, cache=True)
            src = Path(str(res['Local Path'][0]))
            src.replace(out / f'{oid}_lc.fits'); ok = True
            break
        except Exception as e:
            print('retry', attempt, oid, type(e).__name__, str(e)[:80], flush=True)
            time.sleep(10 * (attempt + 1))
    if not ok: failed += 1
    if i % 20 == 0: print(i, 'of', len(files), 'failed so far', failed, flush=True)
print('shard finished; failed', failed, flush=True)
