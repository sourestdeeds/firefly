# TESS

TESS is the default mission (`mission='tess'`). Firefly finds the planet's SPOC light curves on MAST, cuts each
sector into single transits and fits them with TransitFit. The [first fit](../first-fit.md) shows a whole run.

```python
from firefly import firefly

firefly('wasp43b')                                        # every transit in every sector
firefly('wasp43b', curve_sample=0.1, seed=43, nprocs=8)   # a random tenth, repeatable, 8 processes
```

## The data

The time series photometry of TESS (Tenenbaum and Jenkins, 2018) was taken mainly at 120 second cadence in the primary mission, with baselines
from about 27 days to a year, depending on how the sectors overlap. The whole of the CCDs is known as the Full-Frame Images (FFI). Groups of
pixels are downloaded at a shorter cadence for a subset of targets, known as Target Pixel (TP) files, which store the pixels around the star as an
array with one image per stamp. Aperture photometry on each image gives an array of fluxes, the Light Curve (LC) file.

A light curve file holds the flux time series derived from the calibrated two minute and twenty second target pixels. Two photometry types are
available, Simple Aperture Photometry (SAP) and Pre-Search Data Conditioning SAP (PDCSAP). PDCSAP is a flux time series from which common
instrumental systematics have been removed using the Cotrending Basis Vectors (CBV), which represent a set of systematic trends present in the
data for each CCD. Firefly uses PDCSAP. The Mikulski Archive for Space Telescopes (MAST) is a NASA-funded project to support, and provide to the
public, a variety of astronomical archives, with a primary focus on space-based telescopes operating in the optical, ultraviolet and near-infrared
parts of the spectrum.

## What is downloaded

- **The target**: the name is matched to the closest NASA Exoplanet Archive name (`wasp43b` becomes `WASP-43 b`) and a
  line says how close the match was and which others were close. `from firefly import mast; mast('wasp43b')` lists the
  TESS time-series products MAST holds for a planet without fitting anything.
- **The products**: by default the SPOC 120 s light curves (`hlsp=['SPOC']`, `cadence=120`). Other providers and cadences
  can be asked for with `hlsp` and `cadence`. The PDCSAP flux is used.
- **The quality mask**: `bitmask='default'` drops the cadences flagged for attitude tweaks, safe mode, coarse pointing,
  Earth pointing, desaturation, manual exclusion, impulsive outliers, argabrightening and bad calibration; `'hard'`
  also drops the second stray-light flag; anything else keeps every cadence. The run prints how many cadences were
  removed in each sector.

## How the curves are cut

Each sector file is split into one curve per transit. Three arguments control the cut, and the run prints what it did:

| Argument | Default | What it does |
|---|---|---|
| `window` | `12` | The window around each transit, in transit durations (a window of 12 is six durations each side) |
| `window_phase` | `0.15` | Caps the window at this fraction of the period each side (never below 1.5 transit durations). A whole-orbit window would hold the secondary eclipse and the phase curve, which a per-epoch quadratic baseline cannot follow ([ADR 0037](../adr/0037-window-cap-for-short-periods.md)). `None` keeps `window` as given |
| `cutoff` | `0.25` | An epoch is discarded when it has no data within `cutoff` × T14 of the predicted transit |

```{note}
The window cap is the default because it changed WASP-18 b's Rp/R\* from 0.0992 to 0.0975 (published: 0.0972). The
benefit is shown for that one planet; four others fitted out of sample showed neither harm nor benefit. It does not
improve fits in general.
```

## How many curves

Fitting every transit of a short-period planet takes hours. `curve_sample` (0 to 1) fits a random fraction, at least
one curve; `seed` makes the choice repeatable. The seed fixes **which curves** are chosen; TransitFit's nested sampling
has no seed argument, so two runs with one seed still give slightly different fits.

A shallow planet leaves a/R\*, the inclination and b open along a line: read their errors before their values, and compare them with the priors'. See [checking a fit](../checking-a-fit.md).

## Eccentricity

A transit cannot measure the eccentricity. A TESS-only fit therefore never fits it. Where NASA's archive has an eccentricity that is significant, does not look like a tide on the star and would change a/R\* by 3% or more, Firefly fits the circular orbit that has the same transit and **converts its a/R\* and inclination to the archive's orbit** at the end, since those of a circle would be wrong with nothing in the light curve to show it ([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)). Rp/R\* and the impact parameter are the same for both, and the errors of e and ω are added to those of a/R\* and the inclination. Otherwise it fixes a circular orbit, and
prints a line saying so; the uncertainties assume that orbit. `fit_eccentricity=True` fits it with the archive's
priors. The evidence (WASP-12 b and WASP-4 b) is in [ADR 0039](../adr/0039-eccentricity-in-tess-only-fits.md).

## Detrending and normalisation

By default each curve has a quadratic baseline (`detrending_list=[['nth order', 2]]`) and raw flux is passed to
TransitFit, with the coefficient limits at [-1000, 1000] because the flux is in electrons per second. A TESS-only fit
ignores `error_scaling` and `ldtk_uncertainty_multiplier` (a note says so).

For a bright star or a very precise light curve a fit can end with **no transit at all**: a flat model wins because TransitFit's prior on each curve's level is wide. The verdict then says "no valid solution". Fit
the planet again with `level_bound=0.05`:

```python
firefly('KELT-11 b', level_bound=0.05)
```

Each curve is divided by its own median, its level is held within 5% of 1, and the detrending limits follow the star's flux. In experiments with these settings KELT-11 b and WASP-127 b, which fit no transit without them, were fitted in four runs of
four ([ADR 0047](../adr/0047-which-half-of-b5-failed.md)). It is off by default until it has been compared on the planets that already fit well ([ADR 0055](../adr/0055-bound-each-curves-level.md)).

## The folded fit

`fitting_mode='folded'` (the default) fits the curves in batches, then folds all of them on the combined period and
t0 and fits them again together. See [how it works](../how-it-works.md). With two or more filters and none of them
holding three curves the fold cannot measure the period, and Firefly falls back to `fitting_mode='all'` and says so.

## Many processes

`nprocs` runs TransitFit in several processes. Nothing needs to be set or guarded for them ([install](../install.md)). Each worker writes to `firefly/<planet>/worker_logs/`
and the status line counts the batches.

## Output

TESS-only zips go to `firefly/folded/` (or `firefly/all/`), and a row is appended to `firefly/data/spear.csv`. See
[reading the results](../reading-results.md).
