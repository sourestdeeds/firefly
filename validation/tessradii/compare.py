"""
ADR 0073: Rp/R* of Firefly's saved fits of TESS alone against papers dated 2018 or earlier.

    python -I compare.py <ps table: pl_name, pl_refname, pl_ratror> <runs folder>...
"""
import csv
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

LAST, LIMIT, FAR = 2018, -0.03, 0.05


def read(path):
    '''(planet, Rp/R*, b, live points, grade) of a zip of TESS alone, or None.'''
    with zipfile.ZipFile(path) as z:
        names = {n.split('/', 1)[-1]: n for n in z.namelist()}
        if 'output_parameters/Complete_results.csv' not in names or 'variables.txt' not in names:
            return None
        said = z.read(names['variables.txt']).decode(errors='replace')
        mission = re.search(r"mission\s*[:=]\s*(.+)", said)
        if mission and mission.group(1).strip().strip("'\"[]").lower() != 'tess':
            return None
        live = re.search(r'nlive\s*[:=]\s*(\d+)', said)
        rows = list(csv.DictReader(io.StringIO(z.read(names['output_parameters/Complete_results.csv']).decode())))
        best = {r['Parameter']: float(r['Best']) for r in rows if r['Parameter'] in ('rp/r*', 'a/r*', 'inc') and r['Best'] not in ('', '-')}
        grade = ''
        if 'verdict.json' in names:
            v = json.loads(z.read(names['verdict.json']))
            grade = v.get('grade', '')
    planet = re.split(r' (?:NASA|EU|OEC|ORG|SPEARNET) ', Path(path).name)[0]
    return planet, best['rp/r*'], best['a/r*'] * np.cos(np.radians(best['inc'])), int(live.group(1)) if live else 0, grade


if __name__ == '__main__':
    rows, bad = [], 0
    for folder in sys.argv[2:]:
        for path in sorted(Path(folder).expanduser().glob('**/firefly/**/*.zip')):
            try:
                got = read(path)
            except Exception:
                bad += 1
                continue
            if got:
                rows.append((*got, str(path)))
    ours = pd.DataFrame(rows, columns=['planet', 'k', 'b', 'nlive', 'grade', 'path']).drop_duplicates(['planet', 'k', 'b'])
    print(f'{len(ours)} different fits of TESS alone ({bad} zips could not be read)')
    ours = ours[(ours.b < 1) & (ours.nlive >= 100) & ~ours.grade.isin(['no valid solution', 'do not use'])]
    ps = pd.read_csv(sys.argv[1]).dropna(subset=['pl_ratror'])
    ps['year'] = ps.pl_refname.str.extract(r'((?:19|20)\d\d)[a-z]?\s*</a>')[0].astype(float)
    ps = ps[ps.year <= LAST]
    table = pd.DataFrame({'ours': ours.groupby('planet').k.median(), 'runs': ours.groupby('planet').size(),
                          'published': ps.groupby('pl_name').pl_ratror.median(), 'papers': ps.groupby('pl_name').size()}).dropna()
    table['f'] = table.ours / table.published - 1
    print(table.sort_values('f').round(4).to_string())
    f, rng = table.f.to_numpy(), np.random.default_rng(0)
    error = np.std([np.median(rng.choice(f, len(f))) for _ in range(5000)])
    print(f'{len(f)} planets: median f {100 * np.median(f):+.1f} +- {100 * error:.1f}%, mean {100 * f.mean():+.1f} +- {100 * f.std(ddof=1) / len(f) ** .5:.1f}%')
    print(f'from {100 * LIMIT:g}%: {(np.median(f) - LIMIT) / error:+.1f} errors; more than {100 * FAR:g}% off: {", ".join(table.index[abs(table.f) > FAR])}')
