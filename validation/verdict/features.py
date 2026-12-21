"""
ADR 0049: one row for every finished run: what a verdict could be made from (read from the run's own zip and nothing else), and beside it, for the
scoring only, how far the fit is from the published values (the scoreboard's targets, ADR 0023).

    python -I features.py <runs folder> <out.csv>

The columns starting with `true_` are the answer and must never be used by a rule. Read-only: nothing is fitted or downloaded.
"""
import csv
import glob
import io
import math
import os
import re
import statistics as st
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'scoreboard'))
sys.path.insert(0, str(HERE.parents[1]))
from score import target  # noqa: E402

from firefly.utils.binning import red_noise_beta  # noqa: E402


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return math.nan


def table(z, name):
    return pd.read_csv(io.BytesIO(z.read(name)))


def features(path, consensus):
    z = zipfile.ZipFile(path)
    names = z.namelist()
    full = [n for n in names if n.endswith('output_parameters/Complete_results.csv')]
    if not full:
        return None
    root = full[0].split('output_parameters/')[0]
    planet = root.strip('/').split('/')[-1]
    results = table(z, full[0])
    first = results.groupby('Parameter', sort=False).first()
    best = lambda k: number(first.loc[k, 'Best']) if k in first.index else math.nan
    err = lambda k: number(first.loc[k, 'Error']) if k in first.index else math.nan
    k, a, inc = best('rp/r*'), best('a/r*'), best('inc')
    row = dict(planet=planet, k=k, k_err=err('rp/r*'), a=a, a_err=err('a/r*'), inc=inc, inc_err=err('inc'), P=best('P'),
               b=a * abs(math.cos(math.radians(inc))) if a == a and inc == inc else math.nan)
    row['n_filters'] = results[results.Parameter == 'rp/r*'].shape[0]
    priors = [n for n in names if n.startswith(root) and n.endswith(' Priors.csv')]
    if priors:                                              # how far and how narrow the posterior is against its Gaussian prior
        p = table(z, priors[0]).set_index('Parameter')
        for key, value, error in (('inc', inc, row['inc_err']), ('a', best('a/AU'), err('a/AU'))):
            if key in p.index and str(p.loc[key, 'Distribution']) == 'gaussian':
                centre, width = number(p.loc[key, 'Input_A']), number(p.loc[key, 'Input_B'])
                row[f'{key}_pull'], row[f'{key}_narrowing'] = (value - centre) / width, error / width
        if 'rp' in p.index:
            rp = p.loc[['rp']].iloc[0]
            low, high = number(rp['Input_A']), number(rp['Input_B'])
            row['rp_place'], row['rp_narrowing'] = (k - low) / (high - low), row['k_err'] / (high - low)
    variables = [n for n in names if n == root + 'variables.txt']
    said = dict(l.split('=', 1) for l in z.read(variables[0]).decode().splitlines() if '=' in l) if variables else {}
    row['nlive'], row['missions'] = number(said.get('nlive')), said.get('mission', '')
    limit = re.search(r'\[\[-?([\d.eE+]+),', said.get('detrending_limits', ''))
    slopes = results[results.Parameter.str.match(r'^d\d+_\d+$')].Best.map(number).abs()
    row['coefficients'] = len(slopes)
    row['at_limit'] = float((slopes > 0.9 * float(limit[1])).mean()) if limit and len(slopes) else math.nan
    levels, phase, resid, error, chi2, points, depth_points = [], [], [], [], 0.0, 0, 0
    curves = [n for n in names if re.search(r'fitted_lightcurves/t0_f0_e\d+_detrended\.csv$', n)]
    for n in curves:
        d = table(z, n)
        flux, model = d['Normalised flux'].to_numpy(float), d['Best fit curve'].to_numpy(float)
        sigma = d['Flux uncertainty'].to_numpy(float)
        levels.append(float(np.median(flux)))
        r = flux - model
        chi2, points = chi2 + float(np.sum((r / sigma) ** 2)), points + len(r)
        depth_points += int(np.sum(model < 1 - 0.25 * k ** 2)) if k == k else 0
        phase.append(d['Phase'].to_numpy(float)); resid.append(r); error.append(sigma)
    row['curves'], row['points'] = len(curves), points
    if points:
        row['wrong_level'] = float(np.mean([abs(v - 1) > 0.05 for v in levels]))
        row['chi2_per_point'], row['in_transit_points'] = chi2 / points, depth_points
        ph, re_, er = (np.concatenate(v) for v in (phase, resid, error))
        order = np.argsort(ph)
        P = row['P']
        if P == P and P > 0:
            row['beta_folded'] = float(red_noise_beta(ph[order], re_[order], er[order], 10 / (24 * 60 * P)))
        row['depth_sigma'] = k ** 2 * math.sqrt(depth_points) / float(np.median(np.abs(re_ - np.median(re_))) * 1.4826) if depth_points else 0.0
    batches = [n for n in names if re.search(r'(^|/)output_parameters/(filter_\d+_parameters/)?.*full_output\.csv$', n) and 'filter_0' in n]
    if batches:                                             # do the first-stage batches agree on the geometry?
        d = table(z, batches[0])
        for key in ('a/r*', 'inc', 'rp/r*'):
            v = d[d.Parameter == key]
            if len(v) > 1 and 'Error' in v:
                b_, e_ = v.Best.map(number).to_numpy(), v.Error.map(number).to_numpy()
                w = 1 / e_ ** 2
                row[f'batches_{key[:3].strip("/")}'] = float(np.sum(w * (b_ - np.sum(w * b_) / np.sum(w)) ** 2) / (len(v) - 1))
    # the answer
    for label, value, e in (('a/R*', a, row['a_err']), ('i', inc, row['inc_err']), ('Rp/R*', k, row['k_err'])):
        t, source = target(planet, label, consensus)
        key = {'a/R*': 'a', 'i': 'inc', 'Rp/R*': 'k'}[label]
        if t and t[1]:
            row[f'true_{key}'], row[f'true_{key}_err'] = t
            row[f'true_{key}_target_sigma'] = (value - t[0]) / t[1]
    return row


if __name__ == '__main__':
    runs, out = os.path.expanduser(sys.argv[1]), sys.argv[2]
    consensus = pd.read_csv(HERE.parent / 'scoreboard' / 'consensus_2026-12-11.csv')
    rows = []
    paths = sorted(p for p in glob.glob(f'{runs}/**/*.zip', recursive=True) if '/firefly/' in p and 'mastDownload' not in p and '/data/' not in p
                   and '/parity/' not in p)                      # the old parity harness wrote placeholder results, not fits
    for i, path in enumerate(paths):
        try:
            row = features(path, consensus)
        except Exception as e:
            print(f'{path[len(runs) + 1:]}: {type(e).__name__}: {e}')
            continue
        if row:
            rows.append(dict(run=path[len(runs) + 1:].split('/firefly/')[0], zip=os.path.basename(path), size=os.path.getsize(path), **row))
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f'{len(rows)} runs of {len(paths)} zips')
