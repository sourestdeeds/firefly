"""The long cadence files of 40 hosts of confirmed Kepler planets with deep transits (seeded draw from the KOI table)."""
import re, io, os, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
D = os.path.expanduser('~/DEV/firefly-runs/quality_1225/')
q = ("select kepid,kepoi_name,kepler_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_model_snr,koi_kepmag from cumulative "
     "where koi_disposition='CONFIRMED'")
k = pd.read_csv(io.StringIO(requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync', params=dict(query=q, format='csv'), timeout=120).text))
k.to_csv(D + 'koi.csv', index=False)
deep = k[(k.koi_depth > 2000) & (k.koi_model_snr > 100) & (k.koi_period < 60) & (k.koi_duration > 1.5)].drop_duplicates('kepid')
pick = deep.sample(40, random_state=1225).kepid.tolist()
print(len(k), len(deep), pick[:5], flush=True)
s = requests.Session()
def get(kid):
    n = f'{kid:09d}'; base = f'https://archive.stsci.edu/missions/kepler/lightcurves/{n[:4]}/{n}/'
    names = sorted(set(re.findall(r'kplr\d+-\d+_llc\.fits', s.get(base, timeout=60).text)))
    for x in names:
        p = D + 'kepler/' + x
        if not os.path.exists(p):
            r = s.get(base + x, timeout=120); r.raise_for_status(); open(p, 'wb').write(r.content)
    return kid, len(names)
with ThreadPoolExecutor(4) as t:
    for r in t.map(get, pick): print(*r, flush=True)
print('done')
