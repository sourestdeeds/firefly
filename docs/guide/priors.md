# Priors

A prior describes what is already known about a parameter before the fit begins, and restricts the range of values which the
sampler will consider. Firefly generates the priors from the exoplanet archives, prints them as a table, and saves them to
`<planet> Priors.csv` before passing them to TransitFit. They can also be generated without a fit:

```python
from firefly import priors

priors('wasp190b', 'spearnet')
```

```
Priors generated from the SPEARNET Archive for WASP-190 b (TIC 116156517).

+-------------+----------------+--------------+-------------+----------+
| Parameter   | Distribution   |      Input A |     Input B |   Filter |
|-------------+----------------+--------------+-------------+----------|
| P           | fixed          |    5.3677337 |             |          |
| t0          | gaussian       | 2457799.1336 |       0.007 |          |
| a           | gaussian       |  0.064317315 | 0.012863463 |          |
| inc         | gaussian       |    86.547126 |   17.309425 |          |
| w           | fixed          |           90 |             |          |
| ecc         | fixed          |            0 |             |          |
| rp          | uniform        |  0.040574652 |  0.12172396 |        0 |
| t14         |                |    307.73573 |             |          |
| host_T      |                |         6400 |         320 |          |
| host_z      |                |        -0.02 |        0.05 |          |
| host_r      |                |          1.6 |        0.08 |          |
| host_logg   |                |         4.17 |      0.2085 |          |
+-------------+----------------+--------------+-------------+----------+
a = 0.064317 AU is a/R* = 8.64 for a host radius of 1.6 solar radii.
```

For a gaussian prior, Input A is the mean and Input B is the standard deviation. For a uniform prior, these are the lower and upper
limits. A fixed prior has only a single value. The transit duration `t14` is given in minutes, and is used to split the
lightcurves rather than in the fit itself.

## Required parameters

To establish which planets can be fitted, two conditions must be considered. The minimum ephemera required for retrieval consist of
the period P, transit mid-point t0, semi-major axis a, inclination i and the ratio of the planet to its host star rp. The additional
values of eccentricity ecc and periastron w are optional, and taken into account if they exist. Otherwise default values of ecc 0 and
w 90 are used.

A viable candidate should satisfy both the existence of a full set of ephemera and a lightcurve data product. Each archive was tested
to ascertain which provided the most candidates with full prior information, comprising the Extrasolar Planets Encyclopaedia
(Schneider et al., 2011), the NASA Exoplanet Archive (Akeson et al., 2013), and the Exoplanet Orbit Database (Wright et al., 2011). The
results are given in [ADR 0021](../adr/0021-archive-review.md).

## How each prior is chosen

| Parameter | Prior | Width |
|---|---|---|
| P | Gaussian, or fixed for the SPEARNET archive | The error in the archive, or from [the ephemeris](#the-ephemeris) |
| t0 | Gaussian | 0.007 days, or from [the ephemeris](#the-ephemeris) |
| a | Gaussian | 20% of the archive value, set by `a_prior_width` |
| inc | Gaussian | 20% of the archive value, set by `inclination_prior` |
| w, ecc | Fixed at 90° and 0, or gaussian | See [eccentricity](#eccentricity) |
| rp | Uniform | 0.5 to 1.5 times the archive value |
| host_T, host_z, host_r, host_logg | Used to calculate the limb darkening | The errors in the archive, or an assumed value |

Two of these can be changed by the user:

- `a_prior_width` sets the width of the prior on a, as a fraction of its value. The default of 0.2 was not taken from a published
  source ([ADR 0027](../adr/0027-a-prior-from-stellar-density.md)). Setting this to `'star'` instead calculates a from the mass and
  radius of the star using Kepler's third law, with a width of at least 4.5%. This is intended for small planets, whose lightcurves
  cannot measure a/R\* well, though the result then depends mostly on the star. It is still being tested
  ([ADR 0051](../adr/0051-a-prior-on-a-from-the-star.md)).
- `inclination_prior` sets the width of the prior on the inclination. The default is `'wide'`. Setting this to `'scatter'` uses 3 times
  the error in the archive, or 3° if this is larger ([ADR 0026](../adr/0026-inclination-prior.md)).

## The ephemeris

An accurate ephemeris is essential, since a small error in the period builds up over the years between its publication and the
observations. If the predicted time is wrong, the fit may not find the transit at all. For this reason, the priors on the period and t0
are generated in three steps, each of which is shown in the output.

### Choose the archive

By default, the ephemeris is taken from ExoClock (Kokori et al., 2025, arXiv:2511.14407) where available, and from NASA otherwise. When
compared with TESS transits from 2024 onwards, ExoClock was closer for 85% of 318 planets. Its errors are around 2 times too small, so
these are increased by a factor of 2.05.

NASA is used in place of ExoClock in two cases:

- The two disagree by more than 3 sigma, and the measured transit times of the planet favour NASA by 3 standard errors.
- The error in the ExoClock prediction has grown to more than 10 minutes, and that of NASA is less than half as large. This is the
  case for HD 3167 b, where ExoClock is wrong by an hour ([ADR 0058](../adr/0058-when-exoclock-no-longer-knows-the-time.md)).

If neither archive can predict the transit to within a quarter of its duration, fits which use only TESS will search for it in the
data, by combining every transit, and move t0 to where it is found
([ADR 0060](../adr/0060-find-the-transit-when-the-time-is-not-known.md)).

To always use a particular archive, set `ephemeris_source` to `'nasa'` or `'exoclock'`. The default is `'auto'`
([ADR 0025](../adr/0025-exoclock-ephemeris.md)).

### Move it to the data

The value of t0 is moved to the transit closest to the data, and the width of the prior on the period is set to its error, or the period
is fixed if no error is given. Without this step, WASP-43 b was fitted at the wrong phase
([ADR 0004](../adr/0004-centre-tess-ephemeris-priors.md)).

### Measure it from the lightcurves

The time of each transit is then measured from its lightcurve, and a straight line is fitted to these to obtain a new period and t0. If
the period is more precise than that of the archive, it is used instead, with a prior 5 times as wide as its error. To keep the archive
values, set `data_ephemeris=False`. HST data is not used, as the ramps affect the measured times
([ADR 0015](../adr/0015-data-driven-ephemeris.md)).

These steps are not applied if `fit_ttv` or `edit_priors=True` is used.

## Eccentricity

The eccentricity cannot be measured from transits alone. An eccentric orbit changes the duration and shape of a transit, but a circular
orbit around a star of a different density would have the same effect. As such, the orbit is assumed to be circular in most cases:

- For fits which use only TESS, a circular orbit is always fitted. If the planet is known to be eccentric, the result is then
  converted, as described for [TESS](tess.md#eccentricity). When the eccentricity of WASP-12 b was fitted, the result was 0.079 ± 0.020
  against 0.0447 in the archive, and both a/R\* and the inclination fell outside of the published range. With a circular orbit, both were
  within it ([ADR 0039](../adr/0039-eccentricity-in-tess-only-fits.md)).
- For all other fits, the orbit is circular if the NASA eccentricity is less than 2.45 times its error, since it is then not a clear
  detection ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)). The other archives do not provide a measured error, so if one of
  these is used the eccentricity is fitted.

To change this, set `fit_eccentricity=True` to fit the eccentricity using the archive value as a prior, or `False` to always assume a
circular orbit without converting the result. When `priors()` is used on its own, the archive values are shown unchanged.

If the orbit is assumed to be circular, the errors on the results do not include any uncertainty in the eccentricity. This is stated in
the output.

## Choosing an archive

The `archive` argument of `firefly()` and `priors()` accepts the following:

- `'nasa'`, the default for `firefly()`.
- `'eu'`, the Extrasolar Planets Encyclopaedia.
- `'org'`, the Exoplanet Orbit Database.
- `'all'`, the mean of all archives after outliers are removed.
- `'spearnet'`, the values published by SPEARNET.

The archives are saved in `firefly_runs/data/`, and downloaded again once they are more than 7 days old, or if they were saved by
an older version of Firefly which used fewer values. The start of the output shows which
could be reached.

The choice of archives is explained in [ADR 0021](../adr/0021-archive-review.md) and
[ADR 0024](../adr/0024-archive-plumbing.md). A review of how the priors were chosen in fifteen published fits is given in
[priors in the literature](../priors-in-the-literature.md).

## Starting from a fast fit

With `firefly('wasp4b', prior_start='fit')`, a simple fit of the folded TESS lightcurves is made first, which takes only a few seconds.
The priors on a/R\* and the inclination are then centred on the result, with a width of 5 times its errors, up to that of the archive
prior.

One of two messages is printed:

- `Priors from a fast fit of the folded curve (...)` if the priors were changed.
- `The fast fit of the folded curve (...) is not used: ...` if the result could not be trusted. This occurs if there is no clear transit,
  if two solutions fit equally well, or if the result is far from the archive value.

The result is saved to `fast_fit.json`. The option is disabled by default, as the time saved, and whether the results are unchanged, has
not yet been tested ([ADR 0045](../adr/0045-a-fast-fit-sets-the-prior.md)).

## Missing values

If a value is missing from the archive, such as the inclination or semi-major axis, Firefly calculates it from the others where possible,
and states this in the output ([ADR 0035](../adr/0035-missing-archive-values.md)).

If this is not possible, the message `Missing values detected in the priors for ..., located at:` is printed, and the fit waits for the
user to add the missing values to the priors file. Enter `y` to continue.

## Editing the priors

To change the priors by hand, set `edit_priors=True`. The fit will pause once the priors file has been created, and continue when the
user is ready. The edited values are used exactly as given, without any of the changes to the ephemeris or eccentricity described above.
If a priors file already exists for the planet, this is also kept.
