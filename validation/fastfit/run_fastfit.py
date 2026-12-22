"""
ADR 0045 prototype: the fast fit of the folded curve and the per-curve starting values, on the saved runs of every planet that has one.

    python -I run_fastfit.py --out fastfit.json

Reads each run's zip (the split curves, Priors.csv, TransitFit's result) from the folders below; nothing is downloaded and nothing is fitted by TransitFit.
"""
import argparse
import glob
import json
import os
import re
import sys
import tempfile
import zipfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'marginal'))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
from firefly.analysis import fast_fit as ff  # noqa: E402
import marginal as mg  # noqa: E402

RUNS = os.path.expanduser('~/DEV/firefly-runs')
PLANETS = {          # planet: the run folder whose zip holds its split curves (raw flux, the TESS-only default path)
    'WASP-4 b': 'ecc_1219/WASP-4_b_1', 'WASP-12 b': 'ecc_1219/WASP-12_b_1', 'WASP-39 b': 'shallow_1219/WASP-39_b_D5',
    'WASP-43 b': 'window_cap_1217/WASP-43_b_1', 'WASP-18 b': 'window_cap_1217/WASP-18_b_1', '55 Cnc e': 'shallow_1219/55_Cnc_e_a',
    'KELT-11 b': 'shallow_1219/KELT-11_b_D5', 'WASP-127 b': 'shallow_1219/WASP-127_b_D5', 'HD 3167 b': 'shallow_1219/HD_3167_b_a',
    'TrES-3 b': 'window_cap_1217/TrES-3_b_1', 'WASP-121 b': 'window_cap_1217/WASP-121_b_1', 'WASP-19 b': 'window_cap_1217/WASP-19_b_1',
}
PS_ALL = os.path.join(RUNS, 'scoreboard/ps_all.csv')


def published(planet):
    ps = pd.read_csv(PS_ALL)
    ps = ps[ps.pl_name == planet]
    out = {}
    for key, col in (('rp', 'pl_ratror'), ('a', 'pl_ratdor'), ('inc', 'pl_orbincl')):
        v = ps[col].dropna().values
        if len(v):
            out[key] = (float(np.median(v)), float(v.min()), float(v.max()), len(v))
    return out


def load(planet, folder):
    '''(curves in the order of TransitFit's epochs, their epoch numbers, the folder the zip was extracted to, the star's radius) of a saved run.'''
    zip_path = sorted(glob.glob(f'{RUNS}/{folder}/firefly/folded/*.zip'))[-1]
    work = tempfile.mkdtemp(prefix='fastfit_')
    zipfile.ZipFile(zip_path).extractall(work)
    paths = pd.read_csv(f'{work}/{planet}/data_paths.csv')
    curves, epochs = [], []
    for _, row in paths.iterrows():
        local = f'{work}/{planet}/mastDownload/' + str(row['Path']).split('/mastDownload/')[1]
        if not os.path.exists(local):
            continue
        d = pd.read_csv(local)
        if len(d) > 30:
            curves.append((d.Time.values, d.Flux.values, d['Flux_err'].values))
            epochs.append(int(row['Epochs']))
    log = f'{RUNS}/{folder}/log.txt'
    host_r = float(re.search(r'\|\s*host_r\s*\|[^|]*\|\s*([0-9.]+)\s*\|', open(log).read())[1])
    return curves, epochs, work, host_r


def transitfit_values(work, planet):
    s = pd.read_csv(f'{work}/{planet}/output_parameters/summary_output.csv', dtype=str).set_index('Parameter')
    one = lambda k: float(np.atleast_1d(s.loc[k, 'Best'])[0])
    full = pd.read_csv(f'{work}/{planet}/output_parameters/Complete_results.csv')
    return dict(a=one('a/r*'), inc=one('inc'), rp=one('rp/r*'), q0=one('q0'), q1=one('q1'), table=full)


def main(out):
    results = {}
    for planet, folder in PLANETS.items():
        try:
            curves, epochs, work, host_r = load(planet, folder)
        except (IndexError, FileNotFoundError, OSError, TypeError, AttributeError) as e:
            print(f'{planet}: no saved run ({type(e).__name__}: {e})')
            continue
        pr = pd.read_csv(f'{work}/{planet}/{planet} Priors.csv').set_index('Parameter')
        P, t0 = float(pr.loc['P', 'Input_A']), float(pr.loc['t0', 'Input_A'])
        a_arch = float(pr.loc['a', 'Input_A']) * mg.R_SUN_PER_AU / host_r
        a_width = float(pr.loc['a', 'Input_B']) * mg.R_SUN_PER_AU / host_r
        inc_arch, inc_width = float(pr.loc['inc', 'Input_A']), float(pr.loc['inc', 'Input_B'])
        rp_row = pr.loc[pr.index == 'rp'].iloc[0]
        rp_arch = 0.5 * (float(rp_row['Input_A']) + float(rp_row['Input_B']))
        tf = transitfit_values(work, planet)
        u = mg.q_to_u(tf['q0'], tf['q1'])                            # the limb darkening TransitFit fitted: a stand-in for the LDTk values Firefly would give
        fold = ff.Fold(curves, P, t0, u)
        result = ff.fit_folded(fold, a_arch, rp_arch)
        ok, reasons = ff.trust(result, a_arch, a_width, inc_arch, inc_width)
        best = result['modes'][0]
        prior = ff.proposed_prior(best, a_arch, a_width, inc_arch, inc_width)
        rows = ff.per_curve(fold, best)
        # TransitFit's own per-curve level for comparison: 1/norm = median x L
        table = tf['table']
        norm = table[table.Parameter == 'norm'].copy() if 'norm' in set(table.Parameter) else None
        diffs = []
        if norm is not None:
            norm['Epoch'] = norm['Epoch'].astype(str)
            by_epoch = norm.set_index('Epoch')['Best'].astype(float)
            for row, epoch, level in zip(rows, epochs, fold.level):
                if str(epoch) in by_epoch.index:
                    tf_level = 1.0 / float(by_epoch[str(epoch)])
                    diffs.append((tf_level - level * row['level']) / (level * row['level_err']))
        results[planet] = dict(
            n_curves=len(curves), n_points=int(len(fold.data.t)), host_r=host_r, archive=dict(a=a_arch, a_width=a_width, inc=inc_arch, inc_width=inc_width),
            fit=result, trusted=ok, reasons=reasons, prior=prior, transitfit=dict(a=tf['a'], inc=tf['inc'], rp=tf['rp']), published=published(planet),
            per_curve=dict(
                level_ln_narrowing=float(np.median([r['ln_narrowing_level'] for r in rows])),
                a1_ln_narrowing=float(np.median([r['ln_narrowing_a1'] for r in rows])),
                a2_ln_narrowing=float(np.median([r['ln_narrowing_a2'] for r in rows])),
                level_err_median=float(np.median([r['level_err'] for r in rows])),
                reduced_chi2_median=float(np.median([r['reduced_chi2'] for r in rows])),
                transitfit_level_difference_sigma=dict(median=float(np.median(diffs)) if diffs else None, spread=float(np.std(diffs)) if diffs else None, n=len(diffs))))
        print(f'{planet}: {len(curves)} curves, {result["seconds"]} s, trusted {ok} {reasons}', flush=True)
        json.dump(results, open(out, 'w'), indent=1)
    return results


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='fastfit.json')
    main(ap.parse_args().out)
