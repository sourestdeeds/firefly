"""Time every predicted transit in the downloaded TESS light curves with Firefly's own fit_midtime (ADR 0025). Reads no fit."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
from firefly.analysis.ephemeris import fit_midtime
warnings.filterwarnings('ignore')
tasks = pd.read_csv('tasks.csv'); shapes = pd.read_csv('planet_shapes.csv').set_index('planet')
have = {p.name for p in Path('lc').glob('*.fits')}
shard, n = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
out = []
cache = {}
def load(oid):
    f = oid + '_lc.fits'
    if f not in have: return None
    if oid not in cache:
        with fits.open('lc/' + f) as h:
            d = h[1].data; ok = (d['QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME']) & np.isfinite(d['PDCSAP_FLUX_ERR'])
            cache.clear(); cache[oid] = (np.array(d['TIME'][ok], float) + 2457000.0, np.array(d['PDCSAP_FLUX'][ok], float), np.array(d['PDCSAP_FLUX_ERR'][ok], float))
    return cache[oid]
for k, (_, r) in enumerate(tasks.sort_values(['obs_id', 'exo_pred']).iterrows()):
    if k % n != shard: continue
    lc = load(r.obs_id); s = shapes.loc[r.planet]
    rec = dict(planet=r.planet, sector=r.sector, exo_pred=r.exo_pred, nasa_pred=r.nasa_pred, T=np.nan, err=np.nan, chi2r=np.nan, why='')
    if lc is None: rec['why'] = 'no light curve'; out.append(rec); continue
    t, f, e = lc
    gap_min = abs(r.exo_pred - r.nasa_pred) * 1440
    if gap_min > 3 * 1440: rec['why'] = 'predictions more than 3 days apart'; out.append(rec); continue
    centre = 0.5 * (r.exo_pred + r.nasa_pred)
    half = (2.5 * s.t14_min + gap_min / 2) / 1440
    w = np.abs(t - centre) < half
    if w.sum() < 50: rec['why'] = 'no data around the transit'; out.append(rec); continue
    t14_scan = max(s.t14_min, gap_min / 2 + s.t14_min)
    P = s.exo_P
    first = fit_midtime(t[w], f[w], e[w], centre, t14_scan, P, s.rp, s.a, s.inc)
    if isinstance(first, str): rec['why'] = first; out.append(rec); continue
    w2 = np.abs(t - first.time) < 2.5 * s.t14_min / 1440
    second = fit_midtime(t[w2], f[w2], e[w2], first.time, s.t14_min, P, s.rp, s.a, s.inc)
    if isinstance(second, str): rec['why'] = second; out.append(rec); continue
    rec.update(T=second.time, err=second.error, chi2r=second.chi2r)
    out.append(rec)
pd.DataFrame(out).to_csv(f'timed_{shard}.csv', index=False)
print(shard, len(out), 'transits;', int(np.isfinite([o['T'] for o in out]).sum()), 'timed')
