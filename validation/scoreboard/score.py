"""
The scoreboard (ADR 0023): read the runs of one baseline folder and write a table.

    python -I score.py <folder holding <Planet_Name>_<n> run folders> [consensus.csv]

For each planet and each of a/R*, i, Rp/R* and P: the fit's value and error from every run, the target (the
consensus of the published solutions in NASA's ps table, or the paper's value for the tuning set where the register
has one), the distance in combined sigma, and the scatter between runs over the reported error. The uncertainty of
the target is the largest of the consensus spread, a quarter of its range and 0.5% of the median (ADR 0023: a stated
choice, not a published one); for the period the spread and 1e-6 of the median (revised 2026-12-12, see ADR 0023). It also lists what the run printed about its own checks. Read-only: it runs no fit.
"""
import csv
import glob
import io
import math
import re
import statistics as st
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PARAMS = [('a/R*', 'a/r*'), ('i', 'inc'), ('Rp/R*', 'rp/r*'), ('P', 'P')]
# the tuning set's paper values (docs/reference-values.csv, read from the raw text): value, error
PAPER = {
    'WASP-39 b': {'a/R*': (11.37, 0.24), 'i': (87.75, 0.27), 'Rp/R*': (0.1457, 0.0016), 'P': (4.0552765, 3.5e-6)},
    'WASP-43 b': {'a/R*': (4.951, 0.034), 'i': (82.44, 0.76), 'Rp/R*': (0.15764, 0.0005), 'P': (0.81347406, 1e-8)},
    'HAT-P-26 b': {'a/R*': (12.51, 0.07), 'i': (87.82, 0.05), 'P': (4.234503, 1e-6)},
}
FLAGS = ['Ephemeris from the data', 'No data ephemeris', 'misaligned', 'jitter', 'Warning', 'WARNING', 'Traceback']


def results(folder):
    zips = sorted(glob.glob(str(folder / 'firefly' / '**' / '*.zip'), recursive=True))
    if not zips:
        return None
    z = zipfile.ZipFile(zips[-1])
    name = [n for n in z.namelist() if n.endswith('/Complete_results.csv') and 'filter_' not in n]
    if not name:
        return None
    out = {}
    for r in csv.DictReader(io.StringIO(z.read(name[0]).decode())):
        if r['Parameter'] in dict((b, a) for a, b in PARAMS) and r['Error'] not in ('-', ''):
            out.setdefault(r['Parameter'], (float(r['Best']), float(r['Error'])))     # first filter's Rp/R*
    return out


def target(planet, label, table):
    if planet in PAPER and label in PAPER[planet]:
        return PAPER[planet][label], 'paper'
    col = 'inc' if label == 'i' else label           # the consensus table's name for the inclination
    row = table[table.planet == planet]
    if row.empty or pd.isna(row.iloc[0][f'{col} median']):
        return None, ''
    r = row.iloc[0]
    med = float(r[f'{col} median'])
    lo, hi = (float(x) for x in str(r[f'{col} min..max']).split('..'))
    if label == 'P':
        # revised 2026-12-12: a period is known far better than the other three, and 0.5% of it (the floor below)
        # made every period distance 0.0; the spread of the published periods and 1e-6 of the value instead
        return (med, max(float(r[f'{col} spread']), 1e-6 * abs(med))), 'NASA consensus'
    return (med, max(float(r[f'{col} spread']), (hi - lo) / 4, 0.005 * abs(med))), 'NASA consensus'


def main(folder, consensus):
    table = pd.read_csv(consensus)
    folder = Path(folder)
    runs = defaultdict(list)
    for d in sorted(folder.iterdir()):
        m = re.fullmatch(r'(.+)_(\d+)', d.name)
        if d.is_dir() and m:
            runs[m.group(1).replace('_', ' ')].append((int(m.group(2)), d))
    lines = ['| planet | parameter | target | runs (value +- error) | distance in sigma | scatter / error |', '|---|---|---|---|---|---|']
    notes = []
    for planet, items in sorted(runs.items()):
        for n, d in sorted(items):
            log = (d / 'log.txt')
            text = log.read_text(errors='replace') if log.exists() else ''
            # the dynesty notice about the slice option is printed by every run and means nothing
            text = '\n'.join(l for l in text.splitlines() if 'Specifying slice option' not in l)
            hits = {f: text.count(f) for f in FLAGS if text.count(f)}
            if not results(d):
                notes.append(f'- {planet} run {n}: **no result** ({"traceback in the log" if "Traceback" in text else "not finished or failed"})')
            elif hits:
                notes.append(f'- {planet} run {n}: log mentions ' + ', '.join(f'{k} x{v}' for k, v in hits.items()))
        done = [(n, results(d)) for n, d in sorted(items)]
        done = [(n, r) for n, r in done if r]
        for label, key in PARAMS:
            vals = [(n, r[key]) for n, r in done if key in r]
            if not vals:
                continue
            (tv, kind) = target(planet, label, table)
            tgt, who = tv, kind
            mean = st.mean(v for _, (v, _) in vals)
            err = st.mean(e for _, (_, e) in vals)
            cell = '; '.join(f'{v:.6g} +- {e:.2g}' for _, (v, e) in vals)
            if tgt:
                dist = abs(mean - tgt[0]) / math.hypot(err, tgt[1])
                tcell = f'{tgt[0]:.6g} +- {tgt[1]:.2g} ({who})'
            else:
                dist, tcell = float('nan'), 'none'
            scat = st.stdev(v for _, (v, _) in vals) / err if len(vals) > 1 else float('nan')
            lines.append(f'| {planet} | {label} | {tcell} | {cell} | {dist:.1f} | {scat:.2f} |')
    print('\n'.join(lines))
    print('\n**What the runs printed:**\n' + ('\n'.join(notes) if notes else '- nothing'))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else HERE / 'consensus_2026-12-11.csv')
