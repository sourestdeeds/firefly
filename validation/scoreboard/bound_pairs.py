"""
ADR 0055, criterion 4: does `level_bound` make any planet worse? For each pair of finished runs (a folder with firefly/folded/*.zip and log.txt): the three parameters, how far each moved
away from the published median in combined sigma of the pair, whether a transit was lost, and the sampling times.

    python -I bound_pairs.py <ps_all.csv> '<planet>|<run with the bound>|<control>' [...]
"""
import glob
import io
import math
import re
import sys
import zipfile

import pandas as pd

COLUMNS = {'rp/r*': 'pl_ratror', 'a/r*': 'pl_ratdor', 'inc': 'pl_orbincl'}


def read(folder):
    '''{parameter: (value, error)}, b, the share of curves at a wrong level and the sampling seconds of a run, or None if it has no zip.'''
    zips = sorted(glob.glob(f'{folder}/firefly/folded/*.zip'))
    if not zips:
        return None
    with zipfile.ZipFile(zips[-1]) as z:
        table = lambda end: pd.read_csv(io.BytesIO(z.read([n for n in z.namelist() if n.endswith(end)][0])), dtype=str).set_index('Parameter')
        rows = table('output_parameters/summary_output.csv')
        fit = {k: (float(rows.loc[k, 'Best']), float(rows.loc[k, 'Error'])) for k in COLUMNS}
        levels = pd.read_csv(io.BytesIO(z.read([n for n in z.namelist() if n.endswith('curve_levels.csv')][0])))
    found = re.search(r'Sampled \d+(?: of \d+)? batches in ([\d:]+)', open(f'{folder}/log.txt').read())
    seconds = sum(int(v) * 60 ** i for i, v in enumerate(reversed(found[1].split(':')))) if found else 0
    return dict(fit=fit, b=fit['a/r*'][0] * math.cos(math.radians(fit['inc'][0])), wrong=float(((levels['median'] - 1).abs() > 0.05).mean()), seconds=seconds)


def compare(bound, control, published):
    '''(rows, reasons): a row (name, value with, value without, combined sigma moved away) for each parameter, and why the planet fails criterion 4 (empty if it passes).'''
    rows, reasons = [], []
    for name, median in published.items():
        (new, e1), (old, e2) = bound['fit'][name], control['fit'][name]
        away = (abs(new - median) - abs(old - median)) / math.hypot(e1, e2)
        rows.append((name, new, old, away))
        if away > 1:
            reasons.append(f'{name} moved {away:.1f} combined sigma away')
    lost = lambda run: run['b'] > 1 + run['fit']['rp/r*'][0] or run['wrong'] > 0
    if lost(bound) and not lost(control):
        reasons.append('the transit was lost')
    return rows, reasons


if __name__ == '__main__':
    ps = pd.read_csv(sys.argv[1])
    total, failed, done = [0, 0], [], 0
    for planet, *folders in (a.split('|') for a in sys.argv[2:]):
        runs = [read(f) for f in folders]
        if None in runs:
            print(f'{planet}: not finished')
            continue
        done += 1
        published = {k: float(ps[ps.pl_name == planet][c].dropna().median()) for k, c in COLUMNS.items()}
        rows, reasons = compare(*runs, {k: v for k, v in published.items() if math.isfinite(v)})
        total = [t + r['seconds'] for t, r in zip(total, runs)]
        failed += [planet] if reasons else []
        print(f"{planet}: {'FAILS: ' + '; '.join(reasons) if reasons else 'passes'} (b {runs[0]['b']:.2f} against {runs[1]['b']:.2f}; sampling {runs[0]['seconds'] / 60:.0f} min against {runs[1]['seconds'] / 60:.0f})")
        for name, new, old, away in rows:
            print(f'    {name:6s} {new:.5g} against {old:.5g}, published {published[name]:.5g}, moved away {away:+.2f}')
    print(f'{done} pairs read, {len(failed)} fail ({", ".join(failed) or "none"}); sampling {total[0] / 3600:.1f} h against {total[1] / 3600:.1f} h' + (f', ratio {total[0] / total[1]:.2f}' if total[1] else ''))
