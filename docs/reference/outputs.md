# Output files

This page lists every file created by Firefly. For an explanation of the results themselves, see [reading the results](../reading-results.md). All paths are relative to the
directory in which the fit was started.

## Main folders

| Path | Created by | Contents |
|---|---|---|
| `firefly_runs/<planet>/` | Every fit | The working files, which are added to the zip and then deleted if `clean=True` |
| `firefly_runs/<fitting_mode>/<planet> <archive> <hlsp> <date>.zip` | Fits with only TESS | The zip file of the fit. With `fit_ttv`, this is in `firefly_runs/ttv/<fitting_mode>/` |
| `firefly_runs/<planet> <missions> <date>.zip` | All other fits | The zip file of the fit |
| `firefly_runs/Exception/` | Fits which failed | The files created before the error occurred |
| `firefly_runs/plots/density/`, `densitynoerr/`, `folded/` | Every fit | Copies of the density plots, with and without error bars, and the folded plots. With several filters there is one for each (`<planet> filter_N.png`) |
| `firefly_runs/plots/oc/` | `fit_ttv` | The O-C plots |
| `firefly_runs/queue/<planets> <date>/`, or `firefly_runs/queue/<name>/` if named | [`Queue`](../guide/queue.md) | The progress of the queue (`queue.json`), the table of results (`summary.csv`), a log for each planet, and the files used to share the cores (`cores/`) |
| `firefly_runs/velocities/<planet>/` | `velocities()` | The velocities used (`velocities.csv`), the results (`result.json`) and a plot (`<planet> velocities.png`) |

## Tables and downloaded data

| Path | Created by | Contents |
|---|---|---|
| `firefly_runs/data/spear.csv` | Fits with only TESS | A row for each fit, containing the archive values, the results and their errors, the limb darkening, and the values from the density plot. Since version 0.52.0, Rp/R\*, a and the inclination are the median of the posterior. In older rows they are the single best sample |
| `firefly_runs/data/spear_ttv.csv` | `fit_ttv` | The same, along with the statistics from the O-C plots |
| `firefly_runs/data/*.csv.gz` | Every fit | The exoplanet archives (`nasa`, `eu`, `org`, `oec`, `exoclock`), which are downloaded again after 7 days. A new run folder copies them from the shared cache (see [environment variables](environment.md)) |
| `firefly_runs/data/TESS_filter_path.csv`, `firefly_runs/data/cache/` | Every fit | The TESS filter, and data saved by astropy. The limb darkening files of LDTk are kept in the shared cache, or in `firefly_runs/data/ldtk/` if that is off |
| `firefly_runs/data/hst/<planet>/iraclis-<version>/` | `mission='hst'` | The HST data before and after reduction, which is used again in later fits |
| `firefly_runs/data/velocities/` | `velocities()` | The downloaded velocities, of which HARPS is 45 MB, and the published transit parameters, which are kept for 7 days |
| `firefly_runs/data/ML_nasa_tess_viable.csv.xz` | `gen_tess()` | The list of TESS planets |

## Files within the zip

The main files and their columns are described in [reading the results](../reading-results.md#inside-the-zip). Some are only created in certain cases:

| File | Created when |
|---|---|
| `output_parameters/posterior.csv` | The samples from TransitFit could be read |
| `output_parameters/samples/final_batch_<n>.csv.gz` | The samples from TransitFit could be read, since version 0.63.0. These are the [posterior samples](../reading-results.md#using-the-posterior) of the final fit |
| `output_parameters/samples/filter_<n>_batch_<n>.csv.gz`, and the corner plots in `plots/posteriors/filter_<n>_plots/` | `clean=False`. Before version 0.63.0 the corner plots were always included |
| `output_parameters/orbit.json` | The result of a TESS fit was [converted to an eccentric orbit](../guide/tess.md#eccentricity). This contains the eccentricity, ω and their errors, and the values of the circular orbit which was fitted. The files created by TransitFit contain the circular orbit |
| `preflight.json` | Always, since version 0.43.0. For each filter, this contains the depth of the transit measured before the fit as a fraction of that expected, with its error and S/N, and the duration in minutes with its error ([is the transit in the data](../reading-results.md#is-the-transit-in-the-data)) |
| `mid_times.csv` | The time of each transit could be measured, since version 0.41.0. This contains the epoch, time and error in BJD |
| `verdict.json` | Always, since version 0.38.0. This contains the verdict, along with the reasons and values behind it ([the verdict](../reading-results.md#the-verdict)) |
| `fitting_mode.json` | Always, since version 0.36.0. This contains the fitting mode requested, and the one which was used |
| `filters.csv` | Always, since version 0.36.0. This contains the bandpass of each filter |
| `filter_labels.csv` | The fit includes a mission other than TESS |
| `<planet> density combined.png`, `<planet> density missions.png`, `combined_curve.csv` and `combined_filters.csv` | Two or more filters were fitted, since version 0.64.0. See [every filter in one plot](../reading-results.md#every-filter-in-one-plot) |
| `jumps.csv` | A fit which includes JWST has a [sudden jump](../guide/jwst.md#systematics) in its residuals, since version 0.65.0. This contains the filter, epoch, time, size and error of each |
| `atmosphere.json` | Two or more filters were fitted, and the archive has a measured mass and a temperature for the planet, since version 0.69.0. This contains the difference in Rp/R\* of each filter from the one with the smallest error, in scale heights, sigma and as a fraction ([the radii of the filters](../guide/joint-fits.md#the-radii-of-the-filters)) |
| `bad_points.csv` | `remove_outliers=True` was used, and points were left out of a JWST or CHEOPS lightcurve, since version 0.70.0. This contains the time, flux, error and filter of each |
| `fold_alignment.csv` | Two or more filters were folded |
| `batch_consistency.csv` | A folded fit used several batches, and `plot=True` |
| `fast_fit.json` | `prior_start='fit'` was used. This contains the result of the fast fit, and whether it was used |
| `repair.json` | The fit was repeated after a failure, since version 0.46.0. This contains the name of the first zip, what was changed and why ([repairing a failed fit](../reading-results.md#a-failed-fit-is-repaired-once)) |
| `ttv_traceback.txt` | `fit_ttv` was used, and the O-C plots could not be created |
| `worker_logs/worker_<pid>.log` | More than one process was used |
| `jwst/` | JWST was included. This contains the lightcurves before and after splitting. Any which were created from the spectra are in a separate folder, `<observation>_NRS1/`. The spectra are not kept |

## The star and planet figure

The density plot includes a drawing of the star and planet to scale. Not every value can be measured from a transit, so these come from several sources:

| Source | Values |
|---|---|
| The fit | Rp/R\*, a/R\*, the inclination, the eccentricity and ω, the limb darkening, and from these the impact parameter and the start and end of the transit |
| The archive | The radius and temperature of the star, and the mass of the planet |
| Estimated | The type of planet, and therefore its appearance, using the mass and radius relation of Chen and Kipping (arXiv:1603.08614), and the colour of the star |

A message is included on the figure if the inclination differs from the archive value by more than 3 combined sigma and 3 degrees. The design is described in
[ADR 0036](../adr/0036-star-and-planet-figure.md).

## Reading the files with Python

To read the results of a fit, use `firefly.results.FitResults`, which opens `Complete_results.csv`. The fitted lightcurves of each filter can be read with
`firefly.results.read_fitted_lc`.
