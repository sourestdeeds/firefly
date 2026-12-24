"""
ADR 0071, step 2: a/R* from the star against our saved fits, by the package's own code.
    python -I score_star.py <runs folder> <archive cache folder> <fits csv of score_duration.py> <features.csv>
"""
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
os.makedirs('firefly/data', exist_ok=True)
from firefly.analysis import stars  # noqa: E402
from firefly.prior.archive import ArchiveCatalog  # noqa: E402
from firefly.prior.builder import PriorBuilder  # noqa: E402

runs, cache, fits, features = sys.argv[1:]
for name in ('nasa', 'eu', 'oec', 'exoclock', 'kep'):
    if not os.path.exists(f'firefly/data/{name}.csv.gz'):
        os.symlink(os.path.abspath(os.path.expanduser(f'{cache}/{name}.csv.gz')), f'firefly/data/{name}.csv.gz')
c = ArchiveCatalog()
c.load()
d = pd.read_csv(fits).merge(pd.read_csv(features).drop_duplicates(['planet', 'k', 'a', 'inc'])[['run', 'planet', 'a', 'k']], on=['run', 'planet', 'a'], how='left').drop_duplicates(['run', 'a'])
d = d[~d.run.str.contains('plato|inject|legacy')]                 # simulated planets under a real one's name, and the code before the rewrite
orbit, found = {}, {}
for p in d.planet.unique():
    b = PriorBuilder(p, 'nasa', catalog=c, fit_eccentricity=None, transit_only=True)
    try:
        b.build()
        orbit[p] = b.orbit['g'] if b.orbit else 1.
    except Exception as e:
        print(p, type(e).__name__, e)
        orbit[p] = 1.
    found[p] = stars.ratios(p, float(c.nasa[c.nasa.pl_name == p].iloc[0].pl_orbper), {'NASA': c.nasa, 'EU': c.eu, 'OEC': c.oec})
rule = lambda run: bool(re.search('rule', run))                   # the first version of ADR 0066 fitted the eccentric orbit itself
d['star'] = [stars.questioned(r.a / (1. if rule(r.run) else orbit[r.planet]), found[r.planet]) for r in d.itertuples()]
d['flagged'] = d.flagged.astype(bool)
print(pd.crosstab([d.truth, d.flagged.rename('duration')], d.star).to_string())
print(d[d.star][['run', 'planet', 'truth', 'a', 'flagged']].round(3).to_string(index=False, max_colwidth=45))
print({p: stars.in_words(s) for p, s in found.items()})
