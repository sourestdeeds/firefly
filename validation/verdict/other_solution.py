"""
ADR 0063: the scan of `firefly.analysis.other_solution` on every saved run of one half of the planets, and what a choice of thresholds flags.

    python -I other_solution.py scan <runs folder> <features.csv of features.py> tuning|scoring <out.json>
    python -I other_solution.py choose <tuning.json>                      # the thresholds, by the rule of the ADR
    python -I other_solution.py score <out.json> D n B

The halves are those of the ADR: the planets in alphabetical order, odd places for tuning and even for scoring, with the simulated PLATO planets in the second.
"""
import glob
import itertools
import json
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.other_solution import compare, scan  # noqa: E402
from firefly.analysis.verdict import FAILED  # noqa: E402

from score_verdict import verdict  # noqa: E402

WANTED = re.compile(r'(output_parameters/Complete_results\.csv|fitted_lightcurves/t0_f\d+_e\d+_detrended\.csv|/[^/]* Priors\.csv|/filters\.csv|/verdict\.json)$')
HD3167 = dict(a=4.483, k=0.017265, inc=87.7)            # hd3167_1222/report.txt: it has no row in the consensus file


def scan_zip(path):
    '''The scans of one saved run, with each curve's baseline refitted and with it as the run left it.'''
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as scratch:
        members = [n for n in z.namelist() if WANTED.search(n) and 'mastDownload' not in n]
        z.extractall(scratch, members)
        folder = os.path.join(scratch, [n for n in members if n.endswith('output_parameters/Complete_results.csv')][0].split('/output_parameters')[0])
        if os.path.exists(f'{folder}/filters.csv'):
            low, high = pd.read_csv(f'{folder}/filters.csv').iloc[0, 1:3]
            try:
                if 1050 < float(low) < 1150 and 1600 < float(high) < 1750:
                    return {'skipped': 'WFC3 (its detrending is not a polynomial)'}
            except ValueError:
                pass                                    # a transmission file
        found = scan(folder)
        if 'skipped' not in found:
            found['held'] = {k: v for k, v in scan(folder, baseline=False).items() if k in ('rows', 'rows_no_prior', 'scale')}
        return found


def run_scans(runs, features, half, out):
    table = pd.read_csv(features).drop_duplicates(['planet', 'k', 'a', 'inc'])
    planets = sorted(table.planet.unique())
    mine = planets[0::2] if half == 'tuning' else planets[1::2]
    rows = []
    for r in table.itertuples():
        simulated = r.run.startswith('plato_1222/runs/')
        if r.b > 1 + r.k or r.run.startswith('inject_1221/') or r.missions in ('kepler', 'k2') or 'kepler' in r.run or (half != 'scoring' if simulated else r.planet not in mine):
            continue
        truth = HD3167 if r.planet == 'HD 3167 b' else dict(a=r.true_a, k=r.true_k, inc=r.true_inc)
        name = r.planet
        if simulated:
            with open(os.path.join(runs, 'plato_1222', 'store', r.run[-1] + '.json')) as f:
                truth = {key: v for key, v in json.load(f).items() if key in ('a', 'k', 'inc', 'b')}
            name = 'PLATO ' + r.run[-1]
        path = glob.glob(f'{glob.escape(os.path.join(runs, r.run))}/firefly/**/{glob.escape(r.zip)}', recursive=True)[0]
        try:
            grade = verdict(path)[1]['grade']
            found = scan_zip(path) if grade != FAILED else {'skipped': grade}
        except Exception as e:
            grade, found = '', {'skipped': f'{type(e).__name__}: {e}'}
        known = truth['a'] == truth['a']
        far = known and (abs(r.a / truth['a'] - 1) > .10 or abs(r.k / truth['k'] - 1) > .05 or (not simulated and abs(r.inc - truth['inc']) > 5))
        rows.append(dict(name=name, source=r.run, grade=grade, truth=truth, label='far' if far else 'near' if known else 'unknown', values=dict(a=r.a, k=r.k, inc=r.inc, b=r.b), **found))
        print(name, r.run, rows[-1]['label'], found.get('skipped') or f"{found['curves']} curves, {found['points']} points, {found['seconds']} s", flush=True)
    with open(out, 'w') as f:
        json.dump(rows, f)


def flagged(rows, D, n, B, which='rows'):
    return [dict(r, result=compare(r, D, n, B, which), alone=compare(r, D, n, B, 'rows_no_prior'), held_result=compare(dict(r['held'], run=r['run']), D, n, B)) for r in rows if 'skipped' not in r]


def shares(rows, label, skip=()):
    '''(flagged, all, the share averaged over the planets) of the rows with a label.'''
    by = {}
    for r in rows:
        if r['label'] == label and r['name'] not in skip:
            by.setdefault(r['name'], []).append(r['result']['outcome'] != 'only')
    every = [v for vs in by.values() for v in vs]
    return sum(every), len(every), sum(sum(v) / len(v) for v in by.values()) / max(len(by), 1)


def hd3167(rows):
    '''Criterion 1, as amended: (named, all) of the runs in the wrong mode and in the right one, and how many of the latter name it with the prior included (as it was first written).'''
    mine = [r for r in rows if r['name'] == 'HD 3167 b']
    low, high = ([r for r in mine if r['values']['a'] < 3.5], [r for r in mine if r['values']['a'] > 4])
    reach = lambda r: max(r['result']['a'][1], r['result']['best']['a'])
    return (sum(r['result']['outcome'] != 'only' and reach(r) >= 0.95 * HD3167['a'] for r in low), len(low),
            sum(r['result']['outcome'] != 'only' and r['alone']['a'][0] < 3.3 for r in high), len(high), sum(r['result']['outcome'] != 'only' and r['result']['a'][0] < 3.3 for r in high))


def show(rows):
    for label in ('near', 'far', 'unknown'):
        print(label, 'flagged %d of %d, by planet %.2f' % shares(rows, label), '| by the light curves alone %d' % sum(r['alone']['outcome'] != 'only' for r in rows if r['label'] == label),
              '| detrending held %d' % sum(r['held_result']['outcome'] != 'only' for r in rows if r['label'] == label))
    print('HD 3167 b: %d of %d in the wrong mode name the right one, %d of %d the other way (%d with the prior included)' % hd3167(rows))
    for r in rows:
        c = r['result']
        print(f"{r['name']:11s} {r['label']:7s} {r['source'][:44]:44s} a {r['values']['a']:6.2f} ({r['truth']['a']:.2f}) k {r['values']['k']:.4f} ({r['truth']['k']:.4f}) b {r['values']['b']:.2f} | {c['outcome']:8s} "
              f"delta {c['delta']:6.1f} b {c['b'][0]:.2f}-{c['b'][1]:.2f} a {c['a'][0]:.2f}-{c['a'][1]:.2f} k {c['k'][0]:.4f}-{c['k'][1]:.4f} | alone a {r['alone']['a'][0]:.2f}-{r['alone']['a'][1]:.2f} | {r['grade']} {r['seconds']} s")


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'scan':
        run_scans(os.path.expanduser(sys.argv[2]), *sys.argv[3:6])
    elif what == 'choose':
        rows, options = json.load(open(sys.argv[2])), []
        for D, n, B in itertools.product((1, 2.71, 4), (0, 1, 2, 3), (4, 6, 9)):
            got = flagged(rows, D, n, B)
            near, far, hd = shares(got, 'near', ['HD 3167 b']), shares(got, 'far', ['HD 3167 b']), hd3167(got)
            allowed = near[0] <= 0.10 * near[1] and hd[0] >= 0.9 * hd[1] and hd[2] >= 0.9 * hd[3]
            options.append((allowed, round(far[2] - near[2], 6), -D, n, B))
            print(f'D {D} n {n} B {B}: near {near[0]}/{near[1]} ({near[2]:.2f}) far {far[0]}/{far[1]} ({far[2]:.2f}) HD 3167 b {hd} {"allowed" if allowed else ""}')
        best = max(options)
        print('chosen: D %g n %g B %g' % (-best[2], best[3], best[4]) if best[0] else 'no set is allowed')
    else:
        show(flagged(json.load(open(sys.argv[2])), *map(float, sys.argv[3:6])))
