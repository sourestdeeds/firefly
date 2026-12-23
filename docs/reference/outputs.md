# Output files

[Reading the results](../reading-results.md) walks through a finished run. This page is the complete list of what Firefly
writes and where, with the working-directory layout.

## Under `./firefly/`

| Path | Written by | Contents |
|---|---|---|
| `firefly/<planet>/` | every run | The run folder, zipped at the end (see below) and removed with `clean=True` |
| `firefly/<fitting_mode>/<planet> <archive> <hlsp> <date>.zip` | TESS-only runs | The zip of the run; `firefly/ttv/<fitting_mode>/` with `fit_ttv` |
| `firefly/<planet> <missions> <date>.zip` | every other run | The zip of the run |
| `firefly/Exception/` | a run that failed | The archived run folder; the traceback is printed |
| `firefly/plots/density/`, `densitynoerr/`, `folded/` | every run | Copies of the density plot (with and without error bars) and the folded plot; one file per filter in a multi-mission run (`<planet> filter_N.png`) |
| `firefly/queue/<planets> <date>/` (`firefly/queue/<name>/` for a queue with a name) | [`Queue`](../guide/queue.md) | `queue.json` (what was done), `summary.csv` (the table), a log for each planet, and `cores/` (the locks of planets that share them) |
| `firefly/plots/oc/` | `fit_ttv` | The O-C plots |
| `firefly/data/spear.csv` | TESS-only runs | One row per fit: the archive values, the fitted limb darkening, the sensitivity numbers and the asymmetric errors; Rp/R\*, a and the inclination are the medians of the posterior since 0.52.0, and the highest-likelihood values in older rows |
| `firefly/data/spear_ttv.csv` | `fit_ttv` | The same plus the O-C statistics |
| `firefly/data/*.csv.gz` | every run | The cached archives (`nasa`, `eu`, `org`, `oec`, `exoclock`), re-downloaded after 7 days |
| `firefly/data/TESS_filter_path.csv`, `firefly/data/cache/`, `firefly/data/ldtk/` | TESS, and the limb-darkening cache | The filter file given to TransitFit, astropy's download cache and the LDTk cache |
| `firefly/data/hst/<planet>/iraclis-<version>/` | `mission='hst'` | The downloaded visits and their reductions, kept between runs |
| `firefly/velocities/<planet>/` | `velocities()` | `velocities.csv` (the velocities used, with their instrument and reference), `result.json` (what the function returns) and `<planet> velocities.png` |
| `firefly/data/velocities/` | `velocities()` | The downloaded velocities (45 MB for HARPS) and, for 7 days, the published transit geometry |
| `firefly/data/ML_nasa_tess_viable.csv.xz` | `gen_tess()` | The viable-target table |

## In the run folder (and the zip)

Names and columns are listed in [reading the results](../reading-results.md#inside-the-zip). The files that appear only in some runs:

| File | Appears when |
|---|---|
| `output_parameters/posterior.csv` | Every fit whose samples could be read |
| `fold_alignment.csv` | A folded fit with two or more filters |
| `batch_consistency.csv` | A folded fit whose batches could be compared (several batches, plotting on) |
| `fast_fit.json` | `prior_start='fit'`: the fast fit of the folded curve, whether it was used and why not |
| `repair.json` | The second fit of a planet whose first failed (since 0.46.0): the first one's zip, what was changed and why ([a failed fit is repaired](../reading-results.md#a-failed-fit-is-repaired-once)) |
| `preflight.json` | Every run (since 0.43.0): for each filter the depth of the transit in the data before the fit, in units of the expected, its error and S/N ([is the transit in the data](../reading-results.md#is-the-transit-in-the-data)) |
| `mid_times.csv` | A run whose curves could be timed (since 0.41.0): the epoch, mid-time and error of each curve, in BJD, before the fit |
| `verdict.json` | Every run (since 0.38.0): the grade, the reasons and the numbers behind them ([the verdict](../reading-results.md#the-verdict)) |
| `fitting_mode.json` | Every run (since 0.36.0, TESS alone included): records the mode that was asked for and the one used, so that a switch from `'folded'` to `'all'` shows in the zip |
| `filters.csv` | Every run (since 0.36.0, TESS alone included): the bandpass of each filter, as TransitFit read it |
| `filter_labels.csv` | A fit that includes JWST, HST, Kepler, K2, CHEOPS or external curves |
| `ttv_traceback.txt` | `fit_ttv` when the O-C plots failed |
| `worker_logs/worker_<pid>.log` | `nprocs` above 1 |
| `jwst/` | JWST in the fit: the downloaded white-light products and the split curves; a curve summed from the spectra is in a folder of its own, `<observation>_NRS1/` (the spectra are not kept) |

## The star and planet figure

The inset on the density plot draws the star and the planet to scale ([ADR 0036](../adr/0036-star-and-planet-figure.md)). Every number it uses
carries its source:

| From | Numbers |
|---|---|
| **The fit** | Rp/R\*, a/R\*, the inclination, the eccentricity and ω, the limb darkening, and from them the impact parameter and the contact times |
| **The archive** | The host's radius and temperature, and the planet's mass |
| **Illustrative** | The planet's class and so its appearance (from Chen & Kipping, arXiv:1603.08614, transition masses and mass-radius relation), and the star's colour: estimates, not measurements |

The inset also flags a fitted inclination that is more than 3 combined sigma, and more than 3 degrees, from the archive's.

## Reading them from Python

`firefly.results.FitResults` reads a run's `Complete_results.csv`; `read_fitted_lc` reads the fitted light curves of a filter. See
the [development notes](../development.md) for the module map.
