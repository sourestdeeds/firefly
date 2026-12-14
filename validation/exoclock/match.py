"""ExoClock against NASA: where do their predicted mid-times differ at a recent epoch? (ADR 0025, step 1; nothing here reads a fit)"""
import json, re
import numpy as np, pandas as pd
ex = json.load(open('planets.json'))
nasa = pd.read_csv('/Users/scharles/DEV/firefly-runs/folding_fix/w39_tess_1/firefly/data/nasa.csv.gz', low_memory=False)
norm = lambda s: re.sub(r'[^a-z0-9.]', '', str(s).lower())
nmap = {norm(n): n for n in nasa.pl_name}
rows = []
T_REF = 2461206.0                       # 2026-06-15, the middle of the TESS sectors that are newer than ExoClock IV
for k, v in ex.items():
    n = nmap.get(norm(v['name']))
    if n is None:
        continue
    r = nasa[nasa.pl_name == n].iloc[0]
    if not (r.pl_orbper > 0 and r.pl_tranmid > 0 and v['ephem_period'] > 0):
        continue
    def at(t0, P, e_t0, e_P):
        N = round((T_REF - t0) / P); return t0 + N * P, float(np.hypot(e_t0, N * e_P)), N
    te, se, Ne = at(v['ephem_mid_time'], v['ephem_period'], abs(v['ephem_mid_time_e1'] or 0), abs(v['ephem_period_e1'] or 0))
    nerr_P = r.pl_orbpererr1 if pd.notna(r.pl_orbpererr1) else np.nan
    nerr_t = r.pl_tranmiderr1 if pd.notna(r.pl_tranmiderr1) else np.nan
    tn, sn, Nn = at(r.pl_tranmid, r.pl_orbper, nerr_t, nerr_P)
    rows.append(dict(planet=n, tic=r.tic_id, P=r.pl_orbper, exo_err_min=se * 1440, nasa_err_min=sn * 1440, gap_min=(te - tn) * 1440 * (1 if abs(te - tn) < r.pl_orbper / 2 else np.nan),
                     sigma=abs(te - tn) / np.hypot(se, sn) if np.isfinite(sn) else np.nan, exo_recent=v['total_observations_recent'], tmag=r.sy_tmag, depth_mmag=v['depth_r_mmag']))
d = pd.DataFrame(rows)
print(len(d), 'planets in both with an ephemeris;', int(d.nasa_err_min.isna().sum()), 'without a NASA ephemeris error')
print('predicted times differ by > 3 sigma:', int((d.sigma > 3).sum()))
for gap in (2, 5, 10, 30):
    print(f'  ... and by more than {gap} min:', int(((d.sigma > 3) & (d.gap_min.abs() > gap)).sum()))
d.to_csv('match_2026-12-12.csv', index=False)
ok = d[(d.sigma > 3) & (d.gap_min.abs() > 5) & d.tic.notna() & (d.tmag < 13)]
print(len(ok), 'candidates (> 3 sigma, > 5 min apart, TIC id, Tmag < 13)')
print(ok.sort_values('gap_min', key=abs, ascending=False)[['planet', 'P', 'gap_min', 'sigma', 'exo_err_min', 'nasa_err_min', 'tmag']].head(12).to_string(index=False, float_format=lambda x: f'{x:.4g}'))
