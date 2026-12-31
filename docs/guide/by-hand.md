# Running the stages by hand

`firefly()` goes from the name of a planet to a finished fit in a single step. In some instances it is useful to run each stage separately, for example to look at the lightcurves before they are fitted, to
replace a prior with your own, or to use settings of TransitFit which Firefly does not offer. This guide goes through a complete fit of WASP-43 b in eight stages, using the same functions as the pipeline.

The full script is [`examples/12_by_hand.py`](https://github.com/sourestdeeds/firefly/blob/main/examples/12_by_hand.py). Each stage below is one of its functions, and leaves its output in
`firefly_runs/WASP-43 b/`. This means that they can also be run one after another in a notebook, with a look at the files in between.

| Stage | What it does | What it leaves |
|---|---|---|
| 1 | Finds the star, the ephemeris and the priors | `WASP-43 b Priors.csv` |
| 2 | Downloads the lightcurves | A csv file for each sector |
| 3 | Cuts them into transits | A csv file for each transit |
| 4 | Checks that the transit is there, and measures its ephemeris | |
| 5 | Changes the priors | The edited `WASP-43 b Priors.csv` |
| 6 | Chooses the lightcurves to fit | `data_paths.csv` and `filters.csv` |
| 7 | Runs TransitFit | `output_parameters/`, `fitted_lightcurves/` and `plots/` |
| 8 | Reads the results and creates the density plot | `WASP-43 b density.png` |

There is another way to change only the priors. With `firefly('wasp43b', edit_priors=True)` the pipeline stops after they have been written, and continues once you have edited the file. This is described in
[priors](priors.md).

## Before starting

The examples assume the following, where `PLANET` is the name exactly as it is written in the archive:

```python
import os
from pandas import DataFrame, read_csv

PLANET = 'WASP-43 b'
FOLDER = f'firefly_runs/{PLANET}'
PRIORS = f'{FOLDER}/{PLANET} Priors.csv'
os.makedirs(FOLDER, exist_ok=True)
```

Two things are taken care of by `firefly()` which need attention here:

- Everything is written to a folder named `firefly` in the current directory. Do not start from the folder which contains the Firefly repository, since the two would be confused.
- If the script uses more than one process, set the environment variables `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to 1 before starting Python, and place the code under
  `if __name__ == '__main__':`. Without this, the processes of TransitFit can stop responding.

## 1. The priors

```python
from firefly import priors
from firefly.prior.archive import catalog

catalog.load()
host_T, host_z, host_r, host_logg, t0, P, t14, *_ = priors(
    PLANET, archive='nasa', user=False, save=True, fit_eccentricity=None, transit_only=True)
host = dict(host_T=host_T, host_z=host_z, host_r=host_r, host_logg=host_logg)
table = read_csv(PRIORS)
```

The values for the star are pairs of a value and its error, and are used for the limb darkening. The period `P` is in days, and the duration `t14` is in minutes. The table contains a row for each prior:

```
+-------------+----------------+--------------+---------------+----------+
| Parameter   | Distribution   |      Input A |       Input B |   Filter |
|-------------+----------------+--------------+---------------+----------|
| P           | gaussian       |   0.81347406 | 0.00081347406 |          |
| t0          | gaussian       | 2457650.4091 |         0.007 |          |
| a           | gaussian       |       0.0142 |       0.00284 |          |
| inc         | gaussian       |         82.6 |         16.52 |          |
| w           | fixed          |           90 |               |          |
| ecc         | fixed          |            0 |               |          |
| rp          | uniform        |  0.079641081 |    0.23892324 |        0 |
| t14         |                |       69.552 |               |          |
| host_T      |                |         4400 |           220 |          |
| host_z      |                |        -0.05 |          0.17 |          |
| host_r      |                |          0.6 |          0.03 |          |
| host_logg   |                |         4.65 |        0.2325 |          |
+-------------+----------------+--------------+---------------+----------+
```

For a gaussian prior, `Input_A` is the centre and `Input_B` is the width. For a uniform prior they are the lower and upper limits, and for a fixed value only `Input_A` is used. Note that the semi-major axis
is in AU. If the file already exists it is not replaced, so delete it to start again.

## 2. The lightcurves

```python
from firefly.missions import FilterSet, TessMission

filters = FilterSet()
files = list(TessMission(PLANET, FOLDER, cadence=120).fetch(filters))
```

Each entry in `files` is the number of the filter and the location of a csv file, with the columns `Time`, `Flux` and `Flux err`. To use your own data instead, write files with the same columns, with the time
in BJD, and add the filter with `filters.add('mine', 600, 700, 'My filter', None)`, where the limits are in nm. Lightcurves which do not need cutting can go directly to stage 6.

## 3. Cutting into transits

```python
from firefly.curves import CurveSet

curves = CurveSet(t0, P, t14, cutoff=0.25, window=12, window_phase=0.15)
for filter_idx, path in files:
    curves.split(path, filter_idx, normalised=True)
print(f'{len(curves)} transits. {curves.cut_summary()}')
```

```
138 transits. Cut 145 epochs from 5 files: kept 138, discarded 7 with no data within 0.25 x T14 of a predicted transit (...
```

Each transit is written to its own file and divided by its median, such that the flux is close to 1. The settings are the same as those of `firefly()`. A transit is left out if it has no data within `cutoff`
times the duration of the predicted time, and up to 6 durations are kept on either side, or 0.15 of the orbit if this is less. The files are listed in `curves.paths`, and this is a good point to plot a few
of them:

```python
d = read_csv(curves.paths[0])
d.plot.scatter('Time', 'Flux')
```

## 4. Is the transit there?

```python
from firefly.analysis import preflight
from firefly.analysis.ephemeris import data_ephemeris, shape_from_priors

shape = shape_from_priors(table, host_r[0])
seen = preflight.measure(preflight.read_curves(curves.paths), t0, P, *shape)

read = [(path, *read_csv(path)[['Time', 'Flux', 'Flux_err']].to_numpy().T, True) for path in curves.paths]
measured = data_ephemeris(read, t0, P, t14, *shape)
```

The script prints the result as:

```
The transit is 0.992 +- 0.002 times as deep as the archive says, with an S/N of 652.
From the transits: P = 0.8134741 +- 1.8e-08 d, t0 = 2459963.92925 +- 2.0e-05
```

The first part compares the depth at the predicted times with that expected from the archive. An S/N below 7 means that no transit can be seen, in which case there is no use in continuing. The second part
measures the time of each transit and fits a straight line through them. If `measured.ok` is `False`, then `measured.reason` explains why this was not possible.

## 5. Changing the priors

```python
if measured.ok:
    fit = measured.fit
    table.loc[table.Parameter == 'P', ['Distribution', 'Input_A', 'Input_B']] = ['gaussian', fit.P, 5 * fit.P_error]
    table.loc[table.Parameter == 't0', ['Distribution', 'Input_A', 'Input_B']] = ['gaussian', fit.T0, 5 * fit.T0_error]
table.to_csv(PRIORS, index=False)
```

This replaces the period and t0 with those measured from the data, using widths of five times their errors, as `firefly()` does. **This step should not be skipped.** The archive value of t0 can be years before the data,
and with the wide prior on the period, the transit can then be fitted at the wrong phase.

Any other prior can be changed in the same way. For example, to narrow the prior on the inclination to 3 degrees:

```python
table.loc[table.Parameter == 'inc', 'Input_B'] = 3.
```

## 6. Choosing the lightcurves

```python
curves.curves = curves.curves[::17][:8]
curves.write_data_paths(f'{FOLDER}/data_paths.csv')
DataFrame(filters.rows, columns=['filter_idx', 'low_wl', 'high_wl']).to_csv(f'{FOLDER}/filters.csv', index=False)
```

TransitFit reads three files. The priors were written in the previous stage, and the other two list the lightcurves and the filters. Only 8 of the 138 transits are used here to save time, which makes the errors
larger. To use all of them, leave out the first line.

## 7. TransitFit

```python
from firefly.transitfit import run_retrieval

limit = 1000 / curves.median_level()
os.makedirs('firefly_runs/data/ldtk', exist_ok=True)
run_retrieval(
    f'{FOLDER}/data_paths.csv', PRIORS, f'{FOLDER}/filters.csv', **host,
    cadence=2, fitting_mode='folded',
    ld_fit_method='coupled', limb_darkening_model='quadratic', ldtk_cache='firefly_runs/data/ldtk',
    detrending_list=[['nth order', 2]], detrending_limits=[[-limit, limit]], normalise_limits=[0.95, 1.05],
    nlive=800, dynesty_sample='rslice', slices=10, n_procs=4, plot=True,
    results_output_folder=f'{FOLDER}/output_parameters',
    final_lightcurve_folder=f'{FOLDER}/fitted_lightcurves',
    plot_folder=f'{FOLDER}/plots')
```

From here on, all of the settings belong to TransitFit. The most important are as follows:

- `fitting_mode='folded'` fits the lightcurves in batches, folds them using the result, and then fits the folded curve. Use `'all'` to fit everything together, which is slower.
- `detrending_list` and `detrending_limits` give the baseline, here a quadratic, and the largest coefficients allowed. `median_level()` is the flux of the star in electrons per second, such that the limits
  are equivalent to 1000 electrons per second.
- `normalise_limits` keeps the level of each lightcurve within 5% of 1. Without this, a flat line can be fitted in place of the transit for bright stars ([the sampler](sampler.md#detrending-and-normalisation)).
- `nlive` is the number of live points. With fewer than around 400, the fit may find the wrong solution.

For JWST or HST, also add `error_scaling=True`, `error_scaling_limits=[1e-7, 1e-2]` and `ldtk_uncertainty_multiplier=10`, and use `[[-1, 1]]` for the detrending limits.

## 8. The results

```python
from firefly.plotting.density import density_scatter

results = read_csv(f'{FOLDER}/output_parameters/Complete_results.csv')
P = float(results.loc[results.Parameter == 'P', 'Best'].iloc[0])
density_scatter(PLANET, len(curves), P, 120)
```

```
Parameter         Best                 Error
        P 8.134741e-01 5.241926478122486e-08
       t0 2.459964e+06 5.792537038953822e-05
     a/r* 4.807963e+00   0.07610880640736613
    rp/r* 1.583570e-01 0.0009301338888815567
      inc 8.193643e+01    0.2969722797086282
```

The last argument of `density_scatter` is the cadence in seconds. The plot is saved as `firefly_runs/WASP-43 b/WASP-43 b density.png`:

![The density plot of WASP-43 b, fitted by hand](../images/density_by_hand.webp)

The fit took 34 minutes with 4 processes, while other fits were running. We can see that the transit is centred at phase 0, with a flat baseline and no clear pattern in the residuals. A-thano et al. (2026, arXiv:2604.05907) found an
a/R\* of 4.83 ± 0.02 and an inclination of 82.03 ± 0.06 from TESS, and as such the values agree within their errors. With only 8 of the 138 transits, the errors are several times larger than those of
the published values.

## What is not included

`firefly()` does more than the stages above. When running them by hand, none of the following are done:

- Values which are missing from the archive are not reported, and nothing is saved if the fit fails.
- The results are the single best sample found by TransitFit, whereas `firefly()` reports the median of the posterior.
- The checks on the finished fit, and [the verdict](../reading-results.md#the-verdict), are not made. In particular, look at the plot to confirm that a transit was fitted, and that the impact parameter is less than 1.
- A failed fit is not repeated.
- For Kepler and K2, the model is not averaged over the length of each exposure.
- The results are not collected into a zip file.

The functions used in stages 2 to 4 and 8 are part of the inside of Firefly, and may change between versions. For this reason, we recommend noting the version used along with any results
(`firefly.__version__`).
