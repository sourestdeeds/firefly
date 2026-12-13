"""The transits of the forward candidates that fall inside a TESS sector from 2024 on, as each source predicts them (ADR 0025)."""
import json, re
import numpy as np, pandas as pd
JD_2024 = 2460310.5
ex = json.load(open('planets.json'))
norm = lambda s: re.sub(r'[^a-z0-9.]', '', str(s).lower())
exn = {norm(v['name']): v for v in ex.values()}
cand = pd.read_csv('forward_candidates.csv')
nasa = pd.read_csv('/Users/scharles/DEV/firefly-runs/folding_fix/w39_tess_1/firefly/data/nasa.csv.gz', low_memory=False).set_index('pl_name')
full = pd.read_csv('/Users/scharles/DEV/firefly-runs/scoreboard/pscomppars_full.csv').set_index('pl_name')
sec = json.load(open('sectors_cache.json'))
rows, planets = [], []
for _, c in cand.iterrows():
    n = c.planet; v = exn[norm(n)]; r = nasa.loc[n]; f = full.loc[n]
    if isinstance(r, pd.DataFrame): r = r.iloc[0]
    if isinstance(f, pd.DataFrame): f = f.iloc[0]
    t14 = (f.pl_trandur * 60 if pd.notna(f.pl_trandur) else (v.get('duration_hours') or np.nan) * 60)
    rp = f.pl_ratror if pd.notna(f.pl_ratror) else v.get('rp_over_rs')
    a = f.pl_ratdor if pd.notna(f.pl_ratdor) else v.get('sma_over_rs')
    inc = f.pl_orbincl if pd.notna(f.pl_orbincl) else v.get('inclination')
    if not all(x and np.isfinite(x) and x > 0 for x in (t14, rp, a, inc)):
        continue
    exo = (v['ephem_mid_time'], abs(v['ephem_mid_time_e1'] or 0), v['ephem_period'], abs(v['ephem_period_e1'] or 0))
    nas = (r.pl_tranmid, r.pl_tranmiderr1 if pd.notna(r.pl_tranmiderr1) else np.nan, r.pl_orbper, r.pl_orbpererr1 if pd.notna(r.pl_orbpererr1) else np.nan)
    planets.append(dict(planet=n, tic=c.tic, t14_min=t14, rp=rp, a=a, inc=inc, exo_t0=exo[0], exo_t0e=exo[1], exo_P=exo[2], exo_Pe=exo[3],
                        nasa_t0=nas[0], nasa_t0e=nas[1], nasa_P=nas[2], nasa_Pe=nas[3], tmag=c.tmag, ttv_flag=r.ttv_flag, gap_min=c.gap_min))
    for s in sec.get(c.tic, []):
        if len(s) < 4 or s[1] < JD_2024:
            continue
        lo, hi = s[1] + 0.5 * t14 / 1440, s[2] - 0.5 * t14 / 1440
        epochs = set()
        for (t0, _, P, _) in (exo, nas):
            for k in range(int(np.ceil((lo - t0) / P)), int(np.floor((hi - t0) / P)) + 1):
                epochs.add(k)
        # keep a transit once, identified by the exoclock epoch nearest it
        seen = []
        for k in sorted(epochs):
            te = exo[0] + k * exo[2]
            if not any(abs(te - x) < 0.3 * exo[2] for x in seen):
                seen.append(te)
                rows.append(dict(planet=n, tic=c.tic, sector=s[0], obs_id=s[3], exo_pred=te,
                                 nasa_pred=nas[0] + round((te - nas[0]) / nas[2]) * nas[2]))
t = pd.DataFrame(rows); p = pd.DataFrame(planets)
t.to_csv('tasks.csv', index=False); p.to_csv('planet_shapes.csv', index=False)
print(len(p), 'planets with a complete shape;', t.planet.nunique(), 'with a predicted transit in a 2024+ sector;', len(t), 'transits in', t[['tic', 'sector']].drop_duplicates().shape[0], 'sector files')
