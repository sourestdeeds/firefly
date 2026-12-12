"""The planets a forward test can use (ADR 0025): both ephemerides predate the test data. Reads no fit."""
import json, re
import numpy as np, pandas as pd
ex = json.load(open('planets.json'))
nr = pd.read_csv('nasa_refs.csv')
yr = lambda s: int(m.group(1)) if isinstance(s, str) and (m := re.search(r'>\D*?(\d{4})\D*?</a>', s)) else np.nan
nr['year_P'] = nr.pl_orbper_reflink.map(yr); nr['year_t0'] = nr.pl_tranmid_reflink.map(yr)
nr['ref_P'] = nr.pl_orbper_reflink.str.extract(r'>([^<]+)</a>')[0]; nr['ref_t0'] = nr.pl_tranmid_reflink.str.extract(r'>([^<]+)</a>')[0]
m = pd.read_csv('match_2026-12-12.csv').merge(nr[['pl_name', 'year_P', 'year_t0', 'ref_P', 'ref_t0']], left_on='planet', right_on='pl_name', how='left')
norm = lambda s: re.sub(r'[^a-z0-9.]', '', str(s).lower())
refs = {norm(v['name']): v['ephem_parameters_ref'] for v in ex.values()}
m['exo_ref'] = m.planet.map(lambda p: refs.get(norm(p)))
print('matched planets:', len(m), '| ExoClock IV (OSF.IO):', int((m.exo_ref == 'OSF.IO').sum()))
print('NASA period and t0 from different papers:', int((m.ref_P != m.ref_t0).sum()), 'of', len(m))
f = m[(m.exo_ref == 'OSF.IO') & (m.year_P <= 2023) & (m.year_t0 <= 2023) & m.tic.notna() & (m.tmag < 13)]
print('both predate 2024, TIC id, Tmag < 13:', len(f), '| of which disagree > 3 sigma:', int((f.sigma > 3).sum()))
m.to_csv('match_refs_2026-12-12.csv', index=False)
f.to_csv('forward_candidates.csv', index=False)
print(m[m.planet == 'XO-3 b'][['planet', 'gap_min', 'sigma', 'exo_err_min', 'nasa_err_min', 'year_P', 'year_t0', 'ref_P', 'ref_t0', 'exo_ref']].to_string(index=False))
