# Reading the results

A run leaves three things behind: a zip of the whole run, copies of the main plots in `firefly/plots/`, and, for a
TESS-only run, a row in `firefly/data/spear.csv`. Nothing is returned to Python.

## Where things are

```
firefly/
├── folded/WASP-4 b NASA SPOC 19-Dec-2026 09:05:47.zip   TESS-only run: the zip is in a folder named for the fitting mode
├── data/spear.csv                                       one row per TESS-only fit, appended after each run
├── plots/
│   ├── density/WASP-4 b.png                             the density plot
│   ├── densitynoerr/WASP-4 b.png                        the same without error bars
│   └── folded/WASP-4 b.png                              the folded fit
└── WASP-4 b/                                            the run folder (zipped, then removed with clean=True)
```

- A TESS-only fit zips into `firefly/<fitting_mode>/` (`firefly/folded/`, or `firefly/all/`), and into
  `firefly/ttv/<fitting_mode>/` with `fit_ttv`. Any other run zips straight into `firefly/`, named for the planet, the
  missions and the time (for example `WASP-39 b TESS+JWST 19-Dec-2026 10:33:56.zip`).
- A run that failed is archived into `firefly/Exception/` and its traceback printed.
- The zip is the record of the run. `clean=True` (the default) removes the TransitFit quicksaves (TESS) or the run folder (other
  missions) once the zip is written.

## Inside the zip

Real file tree from a WASP-4 b run (126 curves, one filter). Numbers in names (`e0`, `e1`, ...) are epochs.

| Path | What it holds |
|---|---|
| `WASP-4 b Priors.csv` | The priors Firefly gave TransitFit: `Parameter, Distribution, Input_A, Input_B, Filter` |
| `variables.txt` | Every argument of the call, so that the run can be repeated; with `level_bound` in a fit that is not of TESS alone, also the detrending limits of each filter |
| `transitfit_priors.txt` | The priors as TransitFit read them (a/R\* converted from AU, and so on) |
| `transitfit.log` | TransitFit's own messages, kept out of the console |
| `data_paths.csv` | Each curve's file, telescope, filter, epoch and detrending index |
| `verdict.json` | The grade of the fit, the reasons and the numbers they come from; see [the verdict](#the-verdict) |
| `curve_levels.csv` | The median flux of every curve the fit returned (`filter, epoch, median, points`); see [the wrong-level check](reference/warnings.md) |
| `fold_alignment.csv` | Folded fits with several filters only: each filter against the ephemeris it was folded with |
| `filters.csv` | The bandpass of each filter (for TESS, its transmission file), as TransitFit read it |
| `filter_labels.csv` | Fits that include JWST, HST or your own curves: the label of each filter |
| `output_parameters/posterior.csv` | **The result for Rp/R\*, a/R\*, the inclination and b** (since 0.52.0): `Parameter, Filter, Median, Lower_error, Upper_error, Best, Below`; see [the result files](#the-result-files) |
| `output_parameters/summary_output.csv` | TransitFit's own table, and the result for P, t0 and the limb-darkening `q0` and `q1`: `Parameter, Telescope, Filter, Epoch, Best, Error` |
| `output_parameters/results_with_asymmetric_errors.csv` | The same with lower and upper errors (`Lower_error, Upper_error`) round `Best` |
| `output_parameters/Complete_results.csv` | Every parameter including the fixed ones (eccentricity, ω) |
| `output_parameters/full_output.csv` | One row per parameter per batch (`Batch` column) |
| `output_parameters/filter_N_parameters/` | The same tables for filter N alone, and the batch quicksaves until cleaned |
| `fitted_lightcurves/t0_f0_e0_detrended.csv` | One file per curve (`t<telescope>_f<filter>_e<epoch>`): `Time, Phase, Normalised flux, Flux uncertainty, Best fit curve`, after detrending |
| `fitted_lightcurves/quicklook/quick_plot-folded_curve_filter_N.csv` | The folded curve of a filter: `Time, Flux, Flux_err` |
| `WASP-4 b density.png` and its `noerr`, `noresid` and `noresiderr` variants | The density plot with and without error bars and residuals; one set per filter in a multi-mission run (`density filter_0.png`) |
| `plots/folded_curves/` | The folded fit of each filter, with and without error bars, and a quick-look phase plot |
| `plots/individual_curves/` | One plot per curve, with and without error bars |
| `plots/posteriors/` | The posterior corner plots of every batch, with their asymmetric-error csv |
| `quick_plots/` | One plot per split curve, to check the transit window (made before the fit) |
| `mastDownload/`, `jwst/` | The downloaded light curves and the split curves cut from them (removed from the run folder with `clean`) |
| `worker_logs/` | What each worker process printed (only with `nprocs` above 1) |

### The result files

`posterior.csv` is the table to quote Rp/R\*, a/R\*, the inclination and b from. It has the **median of the posterior** and the distances to its 16th and 84th percentiles; the Results block at the end of a run, `spear.csv` and the inset of the density plot show the same numbers. For WASP-4 b (32 of its 126 TESS curves):

```
Parameter,Filter,Median,Lower_error,Upper_error,Best,Below
a/r*,-,5.400866304879977,0.08031999218274333,0.05966073327628152,5.384336421838222,0.41648397711689183
inc,-,88.18833088324085,0.8405007571624878,1.0768994312758906,87.95983462022393,0.4016116353457788
rp/r*,0,0.1517329258878186,0.0006178057196306042,0.0007579545668319199,0.15203867457666204,0.6631450038846043
b,-,0.17060486061568553,0.1004335821500688,0.07584266475513624,0.1916828027928364,0.5969617533600869
```

- `Best` is TransitFit's value, the sample of highest likelihood, and `Below` the share of the posterior under it. That sample leaves the prior out, and where the light curves hardly tell the solutions apart chance decides which one it is: near 0 or 1 it is in the tail.
- The median of each parameter is a summary and not a model: a/R\* and i of this table need not together give the transit that fits best. The fitted curves in `fitted_lightcurves/` are those of `Best`.
- The file is missing if TransitFit's samples could not be read or the sampler was stopped early; the run then says so and reports `Best`, as every run did before 0.52.0 ([ADR 0065](adr/0065-report-the-middle-of-the-posterior.md)).

`summary_output.csv` is TransitFit's own table and holds the rest. For WASP-4 b:

```
Parameter,Telescope,Filter,Epoch,Best,Error
a/r*,-,-,-,5.442312323842792,0.03737367784035201
a/AU,-,-,-,0.023082077300797147,0.0011649382906314168
inc,-,-,-,88.35029665976803,0.6255094900013486
rp/r*,-,0,-,0.152196750971277,0.000395389297147012
q0,-,0,-,0.3429006607031652,0.010248384340353996
q1,-,0,-,0.2965573663789473,0.008687699498262518
P,-,-,-,1.3382310048348227,-
```

- A `-` in the Telescope, Filter or Epoch column means the parameter is shared (a/R\*, inclination and P are the same for
  every filter in a folded fit); `rp/r*` and the limb-darkening coefficients belong to a filter.
- `q0` and `q1` are the limb-darkening parameters TransitFit fits for the quadratic law (`spear.csv` also carries the
  `u0` and `u1` coefficients).
- The error is a symmetric one, round `Best`; `results_with_asymmetric_errors.csv` has a lower and an upper one.
- The uncertainties of a fit with a fixed circular orbit assume that orbit. The run says so when it fixes the
  eccentricity.

## Is the transit in the data?

Before the fit the run measures the depth of the transit at the predicted times, in the curves it cut and with the archive's transit shape, and says how clearly it stands out:

```
Transit in the data: TESS, depth 0.81 +- 0.0056 of the expected, S/N 143 from 20 curves.
```

This is KELT-11 b, a planet whose fits can lose the transit although it is plainly there. A warning comes in its place when the S/N is under 7.1 (the threshold of the TESS search simulations, Sullivan et al. 2015,
[arXiv:1506.03845](https://arxiv.org/abs/1506.03845)), or when the depth is one that the prior on Rp/R\* cannot reach. **It changes nothing and does not stop the run.** If the fit then finds no transit, the verdict says whether it was in the data.

The depth is a check and not a measurement: for a transit near the star's limb the archive's shape is a poor match, and in tests with transits of known depth 17% of the values, all of them with an
impact parameter above 0.6, were off by more than 15% and three errors ([ADR 0054](adr/0054-is-the-transit-in-the-data.md)).

## The verdict

After the fitted values the run says in one of three grades what its own files say about the fit, and why. This is HD 3167 b, a small planet whose
inclination a transit hardly measures:

```
Verdict: questionable solution.
- The inclination is weakly constrained by the data: its uncertainty is 0.25 of the prior's width, so it and a/R* may be one of several degenerate solutions.
- a/R* is weakly constrained by the data: its uncertainty is 0.66 of the prior's width, so it and the inclination may be one of several degenerate solutions.
Not tested: whether another solution fits equally well (a single run cannot show it).
```

| Grade | Meaning |
|---|---|
| **no valid solution** | The fitted orbit does not transit, the depth is not significant, light curves did not converge in level, or the batches of the first stage converged to different solutions |
| **questionable solution** | There is a transit, and a test says that its values or uncertainties may be off: scatter above the uncertainties, correlated noise, batches that disagree, a geometry that comes mostly from the prior, detrending coefficients at their bounds, a filter offset in phase |
| **no inconsistency found** | None of these. **It does not mean that the values are right** |

(Runs of 0.38 to 0.49 say `do not use`, `caution` and `no problem found`.)

**A run can tell that it failed, and often cannot tell that it is biased.** Of 29 saved fits that were far from the published values, 11 had no inconsistency
that the run could find; HD 3167 b's right and wrong solutions fit the data equally well. Compare with the archive's values printed above the verdict, and run a
planet twice before relying on it. The grade, the reasons and the numbers behind them are in `verdict.json`; the thresholds come from Firefly's own runs
and not from a paper ([ADR 0049](adr/0049-a-verdict-on-every-fit.md)).

## A failed fit is repaired once

When the verdict is "no valid solution" for a reason whose remedy has been shown to work, the run fits the planet once more by itself. There is one such case so far: a fit of TESS alone that lost a transit which is plainly in the data. This is KELT-11 b with nothing set but the sampler:

```
Verdict: no valid solution.
- The fitted orbit does not transit: b = 4.30 exceeds 1 + Rp/R* = 1.04.
- The transit depth is not significant: Rp/R* is 2.6 times its uncertainty, under the 5 required.
- 20 of 21 light curves have a fitted level more than 5% from unity: their normalisation did not converge (ADR 0034).
- The transit is present in the data (S/N 143 at the predicted times), so the failure is of the fit and not of the data.
Not tested: whether another solution fits equally well (a single run cannot show it).

The fit lost a transit that is present in the data (S/N 143). Fitting once more with level_bound=0.05, which holds each curve's level (ADR 0057).
```

Both fits are kept: the zip of the first has `failed` at the end of its name, and the second holds `repair.json`, which says what was changed. There is never a third fit. `repair=False` turns it off, and there is none after `edit_priors=True`, for
`fit_ttv`, or when you gave `detrending_limits` or `level_bound` yourself ([ADR 0057](adr/0057-a-failed-fit-is-repaired-once.md)).

## The density plot

![The density plot of WASP-4 b (126 transits from 8 TESS sectors), with the star and the planet inset](images/density_wasp4b.webp)

Every transit of the planet is stacked on one phase axis, so that a transit can be seen where each single curve is
noise. The middle of the transit is in the middle of the plot, also when a visit has more data on one side of it. The scatter is plotted as a density, the binned data and the model are drawn over it, and below it are the
residuals. The lines at the transit's first and fourth contacts (t1 and t4) are muted dots. The inset shows the star
and the planet to scale (ADR 0036); [the output reference](reference/outputs.md#the-star-and-planet-figure) says
where each of its numbers comes from. In a fit of several telescopes each filter has its own plot, never pooled,
because the scatter and the cadence differ by about 10 times.

## The spear.csv table

TESS-only fits append one row per run to `firefly/data/spear.csv`: the planet's archive columns (`pl_name`, `pl_orbper`,
`pl_tranmid`, `pl_orbsmax`, `pl_radj`, `pl_orbincl`, `pl_orbeccen`, `pl_orblper`, each with its `err1`), then the fitted
limb-darkening (`q0`, `q1`, `u0`, `u1` with errors), the number of transits, the date, the archive and the sensitivity
columns of the density plot, and the lower and upper errors of the period, mid-time, a/R\*, Rp/R\* and inclination
(`_lower` and `_upper`, empty where TransitFit wrote none).

## Next step

The numbers should be checked before they are used; see [checking a fit](checking-a-fit.md).
