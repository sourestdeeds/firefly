# TESS

TESS is the default mission, and requires no settings beyond the name of the planet. Firefly downloads the lightcurves from
MAST, splits each sector into separate transits, and fits them with TransitFit. The full output of a fit is described in
[a first fit](../first-fit.md).

```python
from firefly import firefly

firefly('wasp43b')                                        # every transit in every sector
firefly('wasp43b', curve_sample=0.1, seed=43, nprocs=8)   # a random tenth, repeatable, 8 processes
```

## The data

The time series photometry (Tenenbaum and Jenkins, 2018) captured by TESS was mainly at 120 second cadence for its primary
mission, with baselines ranging from approximately 27 days to a year depending on sector overlapping. The entirety of the
CCDs are known as Full-Frame Images (FFI). Groups of pixels are downloaded at a shorter cadence for a subset of targets, known
as Target Pixel (TP) files. Pixels around the star are stored as arrays in the TP, one image per stamp. Aperture photometry is
then performed on each image, which creates an array of fluxes known as a Light Curve (LC) file.

Lightcurves contain flux time series derived from calibrated two minute and twenty second target pixels. Two photometry types
are available, Simple Aperture Photometry (SAP) and Pre-Search Data Conditioning SAP (PDCSAP). PDCSAP is a flux time series
which has common instrumental systematics removed using the Cotrending Basis Vectors (CBV). The CBVs represent a set of
systematic trends present in the lightcurve data for each CCD. Firefly makes use of PDCSAP.

The Mikulski Archive for Space Telescopes (MAST) is a NASA-funded project to support, and provide to the public, a variety of
astronomical archives, with a primary focus on space-based telescopes operating in the optical, ultraviolet and near-infrared
parts of the spectrum.

## Choosing the data

By default, all 120 second lightcurves produced by SPOC are used. To see what is available for a planet without fitting it,
use `mast('wasp43b')`. The following options can be changed:

- `hlsp` sets the provider of the lightcurves. The default is `['SPOC']`.
- `cadence` sets the exposure time in seconds. The default is 120.
- `bitmask` sets which poor quality data are removed. The default is `'default'`, which removes data affected by attitude
  tweaks, safe mode, coarse pointing, Earth pointing, desaturation, manual exclusion, impulsive outliers, argabrightening and
  bad calibration. Setting this to `'hard'` also removes data flagged by the second stray light flag, and any other value keeps
  all data.

SPOC leaves the flux of nearly all such data empty before the lightcurves are released, so in practice the mask itself removes very
little. In 668 lightcurves from sectors 74 to 99, only 625 of 13.9 million points were flagged and still had a flux. All of these were
impulsive outliers, most of them far from their neighbours. The output shows how many points were removed, and how many were already empty.

## Splitting the lightcurves

Each sector is split into one lightcurve for every transit. The amount of data kept around each transit matters, as there must
be enough to establish the baseline, but not so much that other signals are included. Three arguments control this:

| Argument | Default | Meaning |
|---|---|---|
| `window` | `12` | The length of data to keep, in transit durations. A value of 12 keeps six durations on either side of the transit |
| `window_phase` | `0.15` | The maximum length to keep on either side, as a fraction of the period. It is never less than 1.5 transit durations. `None` removes the limit |
| `cutoff` | `0.25` | A transit is discarded if there is no data within `cutoff` × T14 of its predicted time |

The limit set by `window_phase` is needed for planets with short periods. Without it, the window can include the secondary
eclipse and the phase curve, which the quadratic baseline is unable to follow. For WASP-18 b, applying the limit changed
Rp/R\* from 0.0992 to 0.0975, against a published value of 0.0972. This improvement has only been shown for one planet. Four
others were also tested, and showed neither an improvement nor any harm
([ADR 0037](../adr/0037-window-cap-for-short-periods.md)).

## Fitting fewer transits

Fitting every transit of a planet with a short period can take several hours. To reduce this, `curve_sample` fits a random
fraction of the lightcurves, and `seed` ensures that the same lightcurves are chosen each time. As the sampler itself is also
random, two fits with the same seed will still differ slightly.

For small planets it is best to use every transit. Their a/R\*, inclination and impact parameter are difficult to separate, so
the errors should be considered before the values themselves, as described in [checking a fit](../checking-a-fit.md).

## Eccentricity

The eccentricity of an orbit cannot be measured from transits alone. For this reason, fits which use only TESS assume a
circular orbit, and the errors reflect this assumption ([ADR 0039](../adr/0039-eccentricity-in-tess-only-fits.md)).

For a planet which is known to be eccentric, this would give the wrong a/R\*, with no sign of a problem in the lightcurve. To
correct for this, we can make use of the eccentricity measured from radial velocities. A circular orbit with the same transit
is fitted, and its a/R\* and inclination are then converted to those of the eccentric orbit. Rp/R\* and the impact parameter are
the same for both. The errors in the eccentricity and ω are included in the result.

This is applied when the eccentricity in the NASA archive:

- Is at least 2.45 times its error.
- Would change a/R\* by 3% or more.
- Cannot be explained by the tide which the planet raises on the star.

As an example, three eccentric planets were fitted, and their a/R\* compared with published values
([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)):

| Planet | Eccentricity | a/R\* | Published | If assumed circular |
|---|---|---|---|---|
| HAT-P-2 b | 0.517 | 9.20 +0.12 −0.11 | 8.99 +0.39 −0.41 (Pál et al., 2010) | 9.97 |
| HD 17156 b | 0.677 | 23.40 +0.39 −0.36 | 23.19 +0.32 −0.27 (Nutzman et al., 2011) | 50.1 |
| HD 118203 b | 0.314 | 7.36 +0.07 −0.09 | 7.24 ± 0.15 (Pepper et al., 2020) | 8.76 |

If the eccentricity in the archive is wrong, then the converted a/R\* will be too, and the lightcurve cannot show this. To
compare it with the public [radial velocities](radial-velocities.md) of the star, set `cross_check=True`:

```python
firefly('HAT-P-2 b', cross_check=True)
```

A warning is printed if the two disagree, and is repeated in the verdict. The fit itself is not changed. Either of the two may
be at fault. Of the three planets above, HD 17156 b and HD 118203 b agree, whereas a warning is printed for HAT-P-2 b, where it
is most likely our fit to the velocities which is wrong. This is also not a completely independent check, as the value in the
archive is often based on the same velocities. It is most useful for finding an error of 180 degrees in ω, which was detected
for all three. The first time it is used 45 MB is downloaded, after which it takes around half a minute for each planet.

To keep the circular orbit, set `fit_eccentricity=False`. To fit the eccentricity using the archive value as a prior, set
`fit_eccentricity=True`.

## Detrending and normalisation

To remove slow trends from the star and the instrument, a quadratic baseline is fitted to each lightcurve along with the
transit. This is set by `detrending_list=[['nth order', 2]]`.

The limb darkening is kept close to the values given by stellar models. These are known to differ slightly from those measured with TESS (Patel & Espinoza,
2022). For this reason, the fit is allowed to move further from the models, with errors ten times those which the models state
(`ldtk_uncertainty_multiplier=10`). Across 14 well studied planets, this brought the results closer to the published values
([ADR 0090](../adr/0090-scoreboard-with-wider-limb-darkening.md)). The earlier behaviour is given by `ldtk_uncertainty_multiplier=1`.

For some stars, the lightcurves scatter by more than their errors allow, which the verdict reports as a chi-squared per point above 1. By setting
`error_scaling=True`, an additional scatter term is fitted for each lightcurve, so that the errors on the results increase to match. This is not used by
default for TESS. In a test with 96 transits of a known size, the true Rp/R\* was within the error in 58% of the fits, compared with 53% without it, where
68% is expected. A second test without it gave 64%, so how much is gained is uncertain. The errors are therefore improved but remain too small, and each fit takes around a third longer
([ADR 0084](../adr/0084-a-noise-term-for-tess.md)).

TransitFit also fits the level of each lightcurve. If this is left free to vary widely, a fit of a bright star, or of very
precise data, can finish without having found the transit. To prevent this, Firefly divides each lightcurve by its median, and
keeps its level within 5% of 1. The limits on the baseline are then calculated from the flux of the star. KELT-11 b and WASP-127 b
were not fitted correctly without this, whereas with it all four fits were successful
([ADR 0047](../adr/0047-which-half-of-b5-failed.md)).

This is set by `level_bound`, for which the default is 0.05. To turn it off, and pass the flux to TransitFit in electrons per
second with coefficients between −1000 and 1000, use:

```python
firefly('WASP-43 b', level_bound=False)
```

It is also turned off if `fit_ttv`, `normalise=False` or `detrending_limits` is used, or if the baseline is not a polynomial, as it
has not been tested with these. The option was compared on eleven planets which already fit well, and the results are given in
[ADR 0055](../adr/0055-bound-each-curves-level.md).

## Fitting mode

By default, `fitting_mode='folded'` is used, where the lightcurves are fitted in batches, folded using the resulting period and
t0, and then fitted together. This is explained further in [how it works](../how-it-works.md).

If there is more than one filter, and none of them has at least three lightcurves, the period cannot be measured in this way.
Firefly then uses `fitting_mode='all'` instead, and states this in the output.

## Using multiple cores

The batches are fitted at the same time, using two fewer cores than the machine has, up to a maximum of 8. This can be changed
with `nprocs`. The output of each process is saved to `firefly_runs/<planet>/worker_logs/`. Further details are given in
[installation](../install.md#using-multiple-cores).

## Output

The zip file is saved to `firefly_runs/folded/`, or `firefly_runs/all/`, and a row is added to `firefly_runs/data/spear.csv`. All of the files
are described in [reading the results](../reading-results.md).
