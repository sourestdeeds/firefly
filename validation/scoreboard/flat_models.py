"""
Why curves end at the wrong level (ADR 0031, 0034): what the zipped runs say about it.

Reads every zipped run under a folder (default ~/DEV/firefly-runs/scoreboard) and reports, with no new fit:
1. per curve: whether the fitted model is flat (no transit in it) against whether the curve's median normalised flux is
   more than 5% from 1 (the ADR 0034 test);
2. per run: whether the fitted geometry makes the planet miss the star (impact parameter b = a/R* cos i > 1 + Rp/R*)
   against whether the models are flat;
3. per first-stage batch (the unfolded posteriors): the size of the fitted detrending coefficients, against whether that
   batch's geometry misses the star (b > 1.2).
Use: python flat_models.py [folder]
"""
import glob
import io
import os
import re
import sys
import zipfile

import numpy as np
import pandas as pd

folder = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else '~/DEV/firefly-runs/scoreboard')
curves, runs, batches = [], [], []
for path in glob.glob(f'{folder}/**/firefly/folded/*.zip', recursive=True):
    run = path.split('/firefly/')[0]
    planet = os.path.basename(run).rsplit('_', 1)[0]
    try:
        zf = zipfile.ZipFile(path)
    except zipfile.BadZipFile:
        continue
    names = zf.namelist()
    flat = []
    for n in names:
        if re.search(r'fitted_lightcurves/t0_f\d+_e\d+_detrended\.csv$', n):
            d = pd.read_csv(io.BytesIO(zf.read(n)))
            model = d['Best fit curve'].values
            is_flat = bool(np.isclose(model, 1, atol=0, rtol=1e-7).all())
            flat.append(is_flat)
            curves.append((planet, run, abs(d['Normalised flux'].median() - 1) > 0.05, is_flat))
        m = re.search(r'unfolded/batch_\d+_samples_results_with_asymmetric_errors\.csv$', n)
        if m:
            t = pd.read_csv(io.BytesIO(zf.read(n)))
            d = t[t.Parameter.str.startswith('d')]
            if len(d):
                a = t.loc[t.Parameter == 'a', 'Best'].iloc[0]
                inc = t.loc[t.Parameter == 'inc', 'Best'].iloc[0]
                batches.append((planet, d.Best.abs().median(), (d.Upper_error - d.Lower_error).median(),
                                a * np.cos(np.radians(inc)) > 1.2))
    summary = [n for n in names if n.endswith('output_parameters/summary_output.csv')]
    if summary and flat:
        t = pd.read_csv(io.BytesIO(zf.read(summary[0])), dtype=str).set_index('Parameter')
        get = lambda k: float(np.atleast_1d(t.loc[k, 'Best'])[0])
        b, k = get('a/r*') * np.cos(np.radians(get('inc'))), get('rp/r*')
        runs.append((planet, b > 1 + k, np.mean(flat) > 0.5))

curves = pd.DataFrame(curves, columns=['planet', 'run', 'wrong_level', 'flat_model'])
runs = pd.DataFrame(runs, columns=['planet', 'misses_star', 'flat_models'])
batches = pd.DataFrame(batches, columns=['planet', 'median_abs_d', 'width_d', 'misses_star'])
print('1. curves: wrong level (rows) against flat fitted model (columns)')
print(pd.crosstab(curves.wrong_level, curves.flat_model), '\n')
print('2. runs: fitted geometry misses the star (rows) against flat models (columns)')
print(pd.crosstab(runs.misses_star, runs.flat_models), '\n')
print('   by planet')
print(runs.groupby('planet').agg(runs=('misses_star', 'size'), miss_star=('misses_star', 'sum')).to_string(), '\n')
print('3. first-stage batches: detrending coefficients (median over the batch), by whether the batch misses the star')
print(batches.groupby('misses_star').agg(batches=('width_d', 'size'), median_abs_d=('median_abs_d', 'median'),
                                          width_68=('width_d', 'median'), q05_abs_d=('median_abs_d', lambda s: s.quantile(.05)),
                                          max_abs_d=('median_abs_d', 'max')).to_string())
print('\nFor a uniform prior on [-1000, 1000] the median |d| is 500 and the 68% interval is 1360 wide.')
