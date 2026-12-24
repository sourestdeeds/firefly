"""ADR 0079, criteria 2 to 4: the check on our own saved fits of several filters, and on two published pairs.    python -I our_fits.py <folder with planets.csv> <most scale heights>..."""
import csv
import io
import os
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis import atmosphere  # noqa: E402

RIGHT = {'WASP-39 b': 11.37, 'HAT-P-26 b': 12.51, 'WASP-43 b': 4.951}                 # published a/R*, as the scoreboard has them
planets = pd.read_csv(Path(sys.argv[1]).expanduser() / 'planets.csv').drop_duplicates('pl_name').set_index('pl_name')
fits = {}
for path in sorted(Path('~/DEV/firefly-runs').expanduser().glob('**/firefly/*.zip')):
    try:
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            labels = pd.read_csv(z.open([n for n in names if n.endswith('filter_labels.csv')][0])).label.tolist()
            rows = list(csv.DictReader(io.StringIO(z.read([n for n in names if n.endswith('output_parameters/Complete_results.csv')][0]).decode())))
    except (IndexError, zipfile.BadZipFile, KeyError):
        continue
    planet = names[0].split('/')[0]
    radii = {labels[int(r['Filter'])]: (float(r['Best']), float(r['Error'])) for r in rows if r['Parameter'] == 'rp/r*' and r['Filter'].isdigit() and r['Error'] not in ('', '-')}
    a = next(float(r['Best']) for r in rows if r['Parameter'] == 'a/r*')
    if len(radii) > 1 and planet in RIGHT:
        fits[planet, tuple(radii.items())] = (os.path.relpath(path, Path('~/DEV/firefly-runs').expanduser())[:34], planet, a, radii)
print(len(fits), 'different fits of several filters')
for most in map(float, sys.argv[2:]):
    good, bad, prism, wrong = set(), set(), [], []
    for run, planet, a, radii in fits.values():
        found = atmosphere.compare(radii, atmosphere.of_planet(planets.loc[planet], a), most)
        off = abs(a / RIGHT[planet] - 1)
        for c in found:
            key = (planet, c['filter'], round(c['heights'], 1))
            if 'PRISM' in c['filter'] or 'PRISM' in c['with']:
                prism.append(c['far'])
            elif off < 0.05:
                (bad if c['far'] else good).add(key)
        if off > 0.2 and planet == 'HAT-P-26 b':
            wrong.append((run, round(a, 1), any(c['far'] for c in found)))
    h = atmosphere.of_planet(planets.loc['HAT-P-36 b'], 4.87)
    pairs = [atmosphere.compare({'x': x, 'y': y}, h, most)[0] for x, y in (((0.1271, 0.0003), (0.1180, 0.0001)), ((0.1080, 0.0007), (0.1186, 0.0012)))]
    print(f'{most:g} scale heights: right geometry {len(bad)} of {len(bad) + len(good)} filters named {sorted(bad)}; PRISM {sum(prism)} of {len(prism)}; wrong geometry {sum(w[2] for w in wrong)} of {len(wrong)} fits {wrong}; '
          f'HAT-P-36 b ' + ', '.join(f"{p['heights']:.0f} H {'named' if p['far'] else 'not named'}" for p in pairs))
