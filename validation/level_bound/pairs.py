"""
The test of ADR 0062 for a joint default: each planet's fit with the bound off and on.    python -I pairs.py <folder with <planet>_off and <planet>_on>
Values are what a run reports (the medians of posterior.csv); the published ones are the consensus of ADR 0023's table, without the values that score.py takes from single papers.
"""
import ast, csv, glob, io, json, math, os, re, sys, zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PLANETS = {'w39': 'WASP-39 b', 'h26': 'HAT-P-26 b', 'w127': 'WASP-127 b', 'k11': 'KELT-11 b', 'g3470': 'GJ 3470 b'}
COLUMN = {'a/r*': 'a/R*', 'inc': 'inc', 'rp/r*': 'Rp/R*'}


def arm(folder):
    zips = [z for z in glob.glob(folder + '/firefly/**/*.zip', recursive=True) if 'failed' not in os.path.basename(z)]
    assert len(zips) == 1, zips
    with zipfile.ZipFile(zips[0]) as z:
        names = {n.split('/', 1)[-1]: n for n in z.namelist()}
        rows = lambda n: list(csv.DictReader(io.StringIO(z.read(names[n]).decode())))
        labels = {r['filter_idx']: r['label'] for r in rows('filter_labels.csv')} if 'filter_labels.csv' in names else {'0': 'TESS'}
        post = {(r['Parameter'], r['Filter']): (float(r['Median']), float(r['Lower_error']), float(r['Upper_error'])) for r in rows('output_parameters/posterior.csv')}
        text = z.read(names['variables.txt']).decode()
        limits = re.search(r'detrending_limits_by_filter=(\{.*?\})', text.replace('\n', ''))          # the file is wrapped at 80 columns
        limits = {k.split(',')[0].split()[-1]: float(v) for k, v in ast.literal_eval(limits[1]).items()} if limits else {}
        trend, norm = [], []
        for f in labels:
            for r in rows(f'output_parameters/filter_{f}_parameters/filter_{f}_full_output.csv'):
                if re.fullmatch(r'd\d+(_\d+)?', r['Parameter']) and r['Error'] not in ('-', ''):
                    trend.append((f, float(r['Best']), limits.get(f, 1.)))
                if r['Parameter'] == 'norm' and r['Error'] not in ('-', ''):
                    norm.append((f, float(r['Best'])))
        levels = [(r['filter'], float(r['median'])) for r in rows('curve_levels.csv')]
        verdict = json.loads(z.read(names['verdict.json']))
        failed = [n for n in glob.glob(folder + '/firefly/**/*failed*', recursive=True)]
    log = open(folder + '/log.txt').read()
    minutes = float(re.search(r'DRIVER DONE after ([\d.]+) min', log)[1])
    return dict(post=post, labels=labels, trend=trend, norm=norm, levels=levels, grade=verdict['grade'], reasons=verdict['reasons'], minutes=minutes, failed=failed, traceback='Traceback' in log)


def side(value, goal):
    m, lo, up = value
    return up if goal > m else lo


if __name__ == '__main__':
    table = pd.read_csv(HERE.parent / 'scoreboard' / 'consensus_2026-12-11.csv').set_index('planet')
    total = [0., 0.]
    for key, planet in PLANETS.items():
        off, on = (arm(os.path.join(os.path.expanduser(sys.argv[1]), f'{key}_{w}')) for w in ('off', 'on'))
        print(f'=== {planet}: {", ".join(on["labels"].values())}')
        for name, r in (('off', off), ('on', on)):
            b, k = r['post'][('b', '-')][0], max(v[0] for (p, _), v in r['post'].items() if p == 'rp/r*')
            wrong = sum(abs(m - 1) > .05 for _, m in r['levels'])
            print(f'  {name:3} b {b:.3f} against {1 + k:.3f}: {"a transit" if b < 1 + k else "NO TRANSIT"}; curves at a wrong level {wrong} of {len(r["levels"])}; {r["minutes"]:.0f} min; {r["grade"]}; traceback {r["traceback"]}; repeated {bool(r["failed"])}')
            for reason in r['reasons']:
                print('        -', reason[:170])
        if list(off['labels'].values()) != list(on['labels'].values()) or len(off['levels']) != len(on['levels']):
            print(f'  NOT A PAIR: the arms have {len(off["levels"])} curves in {len(off["labels"])} filters and {len(on["levels"])} in {len(on["labels"])}')
            continue
        tess = next(f for f, l in on['labels'].items() if l.startswith('TESS'))
        for p in COLUMN:
            for f in (['-'] if p != 'rp/r*' else list(on['labels'])):
                x, y = off['post'][(p, f)], on['post'][(p, f)]
                line = f'  {p:6} {"" if f == "-" else on["labels"][f][:34]:34} {x[0]:.5f} -> {y[0]:.5f}'
                if f in ('-', tess):
                    goal = float(table.loc[planet, f'{COLUMN[p]} median'])
                    error = math.hypot(side(x, y[0]), side(y, x[0]))
                    further = (abs(y[0] - goal) - abs(x[0] - goal)) / error
                    line += f'   published {goal:g}: {100 * (x[0] / goal - 1):+.1f}% -> {100 * (y[0] / goal - 1):+.1f}%; further off by {further:+.2f} combined errors {"  WORSE" if further > 1 else ""}'
                else:
                    line += f'   moved by {(y[0] - x[0]) / math.hypot(side(x, y[0]), side(y, x[0])):+.2f} combined errors'
                print(line)
        others = [(abs(v) / lim) for f, v, lim in on['trend'] if f != tess]
        edge = [n for _, n in on['norm'] if abs(abs(n - 1) - .05) < .005 or abs(n - 1) > .05]
        print(f'  limits with the bound: {sum(q > .9 for q in others)} of {len(others)} coefficients of the other filters beyond 90% (largest {max(others, default=float("nan")):.2f}); TESS {sum(abs(v) / lim > .9 for f, v, lim in on["trend"] if f == tess)} of {sum(f == tess for f, _, _ in on["trend"])}; '
              f'levels within 0.005 of the edge {len(edge)} of {len(on["norm"])}')
        total[0] += off['minutes']; total[1] += on['minutes']
    print(f'\ntime: {total[0]:.0f} min off, {total[1]:.0f} on, {total[1] / total[0]:.2f} times')
