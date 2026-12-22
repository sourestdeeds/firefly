"""
ADR 0057, criterion 1: on every saved run, would the fit have been repaired, and should it have been? Nothing is fitted.

    python -I replay.py <runs folder> <features.csv of validation/verdict/features.py> <nasa.csv.gz> [<more run folders> ...]

The verdict and the check of the transit in the data (ADR 0054) are made anew from each run's zip, with the package's own code.
"""
import ast
import glob
import os
import re
import sys
import tempfile
import zipfile
from dataclasses import replace

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
from firefly.analysis.ephemeris import shape_from_priors  # noqa: E402
from firefly.analysis.preflight import MIN_SNR, measure, read_curves  # noqa: E402
from firefly.analysis.repair import remedy  # noqa: E402
from firefly.analysis.verdict import gather, judge  # noqa: E402
from firefly.config import FitConfig  # noqa: E402


def setting(text, name, default):
    found = re.search(rf'^{name}\s*[=:]\s*(.*)$', text, re.M)
    try:
        return ast.literal_eval(found[1]) if found else default
    except (ValueError, SyntaxError):
        return found[1]


def replayed(path, nasa):
    '''One row for a run's zip: the mission, S/N in the data, whether a transit was fitted, the grade and whether it would be repaired; None if it holds no finished fit.'''
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as scratch:
        z.extractall(scratch)
        results = glob.glob(f'{scratch}/*/output_parameters/Complete_results.csv')
        if not results:
            return None
        folder = os.path.dirname(os.path.dirname(results[0]))
        planet = os.path.basename(folder)
        said = open(f'{folder}/variables.txt').read() if os.path.exists(f'{folder}/variables.txt') else ''
        mission = setting(said, 'mission', 'tess')
        limits = setting(said, 'detrending_limits', [[-1000, 1000]])
        given = FitConfig(mission=mission, fit_ttv=bool(setting(said, 'fit_ttv', False)), detrending_limits=None if limits in ([[-1000, 1000]], None) else limits)
        config = replace(given)
        config.resolve()
        facts = gather(folder, detrending_limit=config.detrending_limits[0][1], jitter='error_scaling=True' in said)
        snr = np.nan
        if config.as_before and planet in nasa.index:
            priors = pd.read_csv(glob.glob(f'{glob.escape(folder)}/* Priors.csv')[0])
            value = priors.set_index('Parameter')['Input_A'].astype(float)
            curves = glob.glob(f'{glob.escape(folder)}/mastDownload/**/split_curve_*.csv', recursive=True)
            found = measure(read_curves(curves), value['t0'], value['P'], *shape_from_priors(priors, float(nasa.loc[planet, 'st_rad'])))
            if found:
                snr = facts['snr_before'] = found['snr']
        verdict = judge(facts)
        k = max(k for k, _ in facts['radii'])
        return dict(planet=planet, tess=config.as_before, snr=snr, a=facts['a'], inc=facts['inc'], k=k, b=facts['b'], no_transit=facts['b'] > 1 + k, wrong=facts.get('wrong_level', 0), grade=verdict['grade'], given_limits=given.detrending_limits is not None,
                    repaired=remedy({**verdict, 'facts': facts}, config, given) is not None)


if __name__ == '__main__':
    runs, features, nasa = os.path.expanduser(sys.argv[1]), pd.read_csv(sys.argv[2]), pd.read_csv(sys.argv[3], low_memory=False).drop_duplicates('pl_name').set_index('pl_name')
    features = features.drop_duplicates(['planet', 'k', 'a', 'inc'])
    zips = [(r.run, glob.glob(f'{glob.escape(os.path.join(runs, r.run))}/firefly/**/{glob.escape(r.zip)}', recursive=True)[0]) for r in features.itertuples()]
    for more in sys.argv[4:]:
        zips += [(os.path.relpath(p, runs).split('/firefly/')[0], p) for p in sorted(glob.glob(f'{os.path.expanduser(more)}/*/firefly/folded/*.zip'))]
    known = {(r.planet, round(r.k, 6), round(r.a, 4)): r for r in features.itertuples()}
    rows = []
    for run, path in zips:
        row = replayed(path, nasa)
        if row is None:
            continue
        f = known.get((row['planet'], round(row['k'], 6), round(row['a'], 4)))
        near = f is not None and f.true_a == f.true_a and not (abs(f.a / f.true_a - 1) > .10 or abs(f.k / f.true_k - 1) > .05 or abs(f.inc - f.true_inc) > 5)
        rows.append({'run': run, **row, 'near': near})
    d = pd.DataFrame(rows).drop_duplicates(['planet', 'k', 'a', 'inc'])
    lost = d.no_transit | (d.wrong > 0)
    should = d.tess & lost & (d.snr >= MIN_SNR) & ~d.given_limits
    print(f'{len(d)} different fits, {int(d.tess.sum())} of TESS alone; {int(lost.sum())} without a transit; {int(d.near.sum())} near the published values')
    print(f'should be repaired {int(should.sum())}: repaired {int((should & d.repaired).sum())}; should not {int((~should).sum())}: repaired {int((~should & d.repaired).sum())}; near and repaired {int((d.near & d.repaired).sum())}')
    print('\nrepaired:'); print(d[d.repaired].groupby('planet').agg(fits=('run', 'size'), snr=('snr', 'median'), b=('b', 'median')).round(1).to_string())
    print('\nwithout a transit and not repaired:'); print(d[lost & ~d.repaired][['run', 'planet', 'tess', 'snr', 'b', 'wrong', 'grade', 'given_limits']].round(2).to_string(index=False, max_colwidth=50))
    print('\nlowest S/N of a TESS fit:'); print(d[d.tess].sort_values('snr')[['run', 'planet', 'snr', 'grade']].head(5).round(1).to_string(index=False, max_colwidth=50))
