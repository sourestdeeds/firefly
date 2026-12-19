"""
Reads finished runs of the ADR 0040 arms: for each run folder given, the share of curves more than 5% from 1 (curve_levels.csv), Rp/R*, a/R*
and the inclination with their errors against the published median and range of `ps_all.csv` (the distance in published spreads is
1.4826 x the median absolute deviation of the published values), the impact parameter b = a/R* cos i against 1 + Rp/R*, the sampling time
of the first stage and the traceback count of the log.

Use: python norm_arms.py <ps_all.csv> '<planet>' <run folder> [<run folder> ...]    (a run folder holds firefly/folded/*.zip and log.txt)
"""
import csv
import glob
import io
import math
import re
import sys
import zipfile

import numpy as np
import pandas as pd

ps_csv, planet, *folders = sys.argv[1:]
ps = pd.read_csv(ps_csv)
ps = ps[ps.pl_name == planet]
pub = {}
for key, col in (('rp/r*', 'pl_ratror'), ('a/r*', 'pl_ratdor'), ('inc', 'pl_orbincl')):
    v = ps[col].dropna().values
    med = float(np.median(v))
    spread = 1.4826 * float(np.median(abs(v - med)))
    if spread == 0:                      # e.g. KELT-11 b's inclination: most published values are the same number; half the range instead, said below
        spread = (float(v.max()) - float(v.min())) / 2
        print(f'  ({key}: the published spread is 0, half the range {spread:.3g} is used)')
    pub[key] = (med, spread, float(v.min()), float(v.max()))
print(f'{planet}: published ' + '; '.join(f'{k} {m:.5g} (spread {s:.2g}, range {lo:.5g} to {hi:.5g})' for k, (m, s, lo, hi) in pub.items()))
for folder in folders:
    zs = sorted(glob.glob(f'{folder}/firefly/folded/*.zip'))
    if not zs:
        print(f'{folder}: no zip')
        continue
    z = zipfile.ZipFile(zs[-1])
    names = z.namelist()
    summary = [n for n in names if n.endswith('output_parameters/summary_output.csv')][0]
    rows = {r['Parameter']: (float(r['Best']), r['Error']) for r in csv.DictReader(io.StringIO(z.read(summary).decode()))
            if r['Parameter'] in ('rp/r*', 'a/r*', 'inc')}
    levels = [n for n in names if n.endswith('curve_levels.csv')]
    wrong = '-'
    if levels:
        lv = pd.read_csv(io.BytesIO(z.read(levels[0])))
        wrong = f'{(abs(lv["median"] - 1) > 0.05).mean():.2f} of {len(lv)}'
    try:
        log = open(f'{folder}/log.txt').read()
    except OSError:
        log = ''
    tb = log.count('Traceback')
    m = re.search(r'Sampled (\d+)(?: of \d+)? batches in ([\d:]+)', log)
    k, a, i = rows['rp/r*'][0], rows['a/r*'][0], rows['inc'][0]
    b = a * math.cos(math.radians(i))
    dist = sum(abs(rows[key][0] - pub[key][0]) / pub[key][1] for key in rows)
    print(f'{folder}: wrong-level {wrong}; sampled {m.group(1) + " batches in " + m.group(2) if m else "?"}; tracebacks {tb}; b = {b:.2f} (1 + k = {1 + k:.3f})')
    for key in ('rp/r*', 'a/r*', 'inc'):
        v, e = rows[key]
        med, sp, lo, hi = pub[key]
        print(f'   {key:6s} {v:.5g} +- {e[:7]}: {"inside" if lo <= v <= hi else "OUTSIDE"} the published range; {abs(v - med) / sp:.1f} spreads from the median')
    print(f'   summed distance {dist:.1f} published spreads')
