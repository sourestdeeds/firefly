"""
The scoreboard by what a run reports (ADR 0031, "The scoreboard again"): the medians of posterior.csv and their errors, against the targets of score.py. Read-only.

    python -I reported.py <new: a folder below which the zips are> [<baseline folder of score.py>]
"""
import csv
import io
import json
import math
import re
import statistics as st
import sys
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score    # noqa: E402

GEOMETRY = (('a/R*', 'a/r*'), ('i', 'inc'), ('Rp/R*', 'rp/r*'))


def read(path):
    '''(planet, {label: (value, error)}, b, 1 + Rp/R*, verdict, whether it was repaired) of a zip; the medians where the run reports them, otherwise the highest-likelihood values.'''
    with zipfile.ZipFile(path) as z:
        names = {n.split('/', 1)[-1]: n for n in z.namelist()}
        planet = next(iter(names.values())).split('/')[0]
        text = lambda n: z.read(names[n]).decode()  # noqa: E731
        out = {}
        for r in csv.DictReader(io.StringIO(text('output_parameters/Complete_results.csv'))):
            for label, key in score.PARAMS:
                if r['Parameter'] == key and r['Error'] not in ('-', ''):
                    out.setdefault(label, (float(r['Best']), float(r['Error'])))
        b = abs(out['a/R*'][0] * math.cos(math.radians(out['i'][0])))
        if 'output_parameters/posterior.csv' in names:
            for r in csv.DictReader(io.StringIO(text('output_parameters/posterior.csv'))):
                for label, key in GEOMETRY:
                    if r['Parameter'] == key and r['Filter'] in ('-', '0'):
                        out[label] = float(r['Median']), (float(r['Lower_error']) + float(r['Upper_error'])) / 2
                if r['Parameter'] == 'b':
                    b = float(r['Median'])
        verdict = json.loads(text('verdict.json')) if 'verdict.json' in names else {}
        return planet, out, b, 1 + out['Rp/R*'][0], verdict.get('grade', ''), 'repair.json' in names


def table(paths, consensus):
    '''One row for each planet and parameter: the mean of its runs, its error, the target, the distance in combined sigma and in percent.'''
    runs = {}
    for p in paths:
        try:
            planet, *rest = read(p)
        except Exception as e:
            print(f'not read: {p} ({type(e).__name__}: {e})')
            continue
        runs.setdefault(planet, []).append(rest)
    rows = []
    for planet, items in runs.items():
        for label, _ in score.PARAMS:
            got = [r[0][label] for r in items if label in r[0]]
            goal, _ = score.target(planet, label, consensus)
            if not got or not goal:
                continue
            value, error = st.mean(v for v, _ in got), st.mean(e for _, e in got)
            rows.append(dict(planet=planet, parameter=label, value=value, error=error, target=goal[0], sigma=abs(value - goal[0]) / math.hypot(error, goal[1]), percent=100 * abs(value / goal[0] - 1),
                             runs=len(got), apart=(max(v for v, _ in got) - min(v for v, _ in got)) / error, transit=all(r[1] < r[2] for r in items), verdict=' / '.join(sorted({r[3] for r in items})), repaired=any(r[4] for r in items)))
    return pd.DataFrame(rows)


def totals(name, t):
    if t.empty:
        return print(f'{name}: nothing to read')
    shape = t[t.parameter != 'P']
    print(f'{name}: {t.planet.nunique()} planets, {t[~t.transit].planet.nunique()} without a transit ({", ".join(sorted(t[~t.transit].planet.unique())) or "none"}); within 1 sigma {(t.sigma < 1).sum()} and 2 sigma {(t.sigma < 2).sum()} '
          f'of {len(t)}; median distance ' + ', '.join(f'{k} {v:.2f}%' for k, v in shape.groupby('parameter').percent.median().items()))


if __name__ == '__main__':
    consensus = pd.read_csv(HERE / 'consensus_2026-12-11.csv')
    new = table([p for p in sorted(Path(sys.argv[1]).rglob('*.zip')) if 'failed' not in p.name], consensus)
    old = pd.DataFrame()
    if len(sys.argv) > 2:
        last = {d: sorted((d / 'firefly').rglob('*.zip'))[-1] for d in Path(sys.argv[2]).iterdir() if re.fullmatch(r'.+_1', d.name) and list((d / 'firefly').rglob('*.zip'))}
        old = table(last.values(), consensus)
        new = new.merge(old[['planet', 'parameter', 'value', 'error', 'sigma', 'percent']], on=['planet', 'parameter'], how='left', suffixes=('', '_old'))
        new['worse'] = (new.sigma - new.sigma_old > 1)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_rows', 200)
    print(new.round(4).to_string(index=False))
    totals('baseline', old)
    totals('new', new)
