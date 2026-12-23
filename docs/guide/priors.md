# Priors

The priors are the part of a fit that the user does not usually see. Firefly builds them
from the exoplanet archives, shows them in a table before the fit, saves them as `<planet> Priors.csv` and gives that
table to TransitFit.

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

For a `gaussian` row, Input A is the mean and Input B the standard deviation; for `uniform`, the lower and upper limits;
`fixed` has only a value. `t14` is Firefly's estimate of the transit duration in minutes, used to cut the windows.

## What a prior needs

To establish which planets can be fitted, two conditions must be met. The minimum ephemera required for retrieval are the period P, the transit
mid-point t0, the semi-major axis a, the inclination i and the ratio of the planet to its host star rp. The additional values of the eccentricity
and the argument of periastron w are optional, and are taken into account if they exist; otherwise the defaults of ecc 0 and w 90 are used. A viable
target must have both a full set of ephemera and a light curve data product. In lieu of this, each archive was tested to find which provided the most
candidates with full prior information: the Extrasolar Planets Encyclopaedia (Schneider et al., 2011), the NASA Exoplanet Archive (Akeson et al.,
2013) and the Exoplanet Orbit Database (Wright et al., 2011). The choice of archive is in [ADR 0021](../adr/0021-archive-review.md).

## The rules

| Parameter | Prior | Width | Where it comes from |
|---|---|---|---|
| P | Gaussian (fixed in the SPEARNET archive) | The archive's uncertainty, once the ephemeris step has run | Archive, then the data (see below) |
| t0 | Gaussian | 0.007 d, then the data ephemeris | Archive, moved to the transit nearest the data |
| a | Gaussian | `a_prior_width` × a (default 0.2) | Archive; **the 20% has no published source** ([ADR 0027](../adr/0027-a-prior-from-stellar-density.md)). `a_prior_width='star'` centres it on Kepler's third law for the host's mass and makes it as wide as the host is uncertain, at least 4.5% ([ADR 0051](../adr/0051-a-prior-on-a-from-the-star.md)): for a shallow planet, whose light curve hardly measures a/R\*. a/R\* then comes mostly from the star. Being tested; not the default |
| inc | Gaussian | 20% of the archive value (`inclination_prior='wide'`, the original rule) or the larger of 3 × the archive error and 3° (`'scatter'`) | Archive; see [ADR 0026](../adr/0026-inclination-prior.md) |
| w, ecc | Fixed at 90° and 0, or Gaussian | See [eccentricity](#eccentricity) | Archive |
| rp (Rp/R\*) | Uniform, 0.5 to 1.5 times the archive value | | Archive |
| host_T, host_z, host_r, host_logg | Used for limb darkening | | Archive, errors as given or assumed |

## The ephemeris

The period and mid-time priors begin from the best available ephemeris, in three steps
([ADR 0004](../adr/0004-centre-tess-ephemeris-priors.md), [0015](../adr/0015-data-driven-ephemeris.md),
[0025](../adr/0025-exoclock-ephemeris.md)):

1. **Whose ephemeris.** ExoClock's where it has the planet, NASA's otherwise (`ephemeris_source='auto'`, the default). ExoClock's
   ephemeris was closer to TESS transits from 2024 on than NASA's for 85% of 318 planets, but its errors are about 2 times too
   small, so the period prior uses them inflated by 2.05. A guard lets NASA's replace it when the two disagree beyond 3
   (inflated) sigma **and** the planet's own timings favour NASA by 3 standard errors; the run says which it used and why.
   When ExoClock's own error has grown past 10 minutes by today and NASA's is under half of it, NASA's is used outright, and the run says so ([ADR 0058](../adr/0058-when-exoclock-no-longer-knows-the-time.md)); for HD 3167 b ExoClock's prediction is an hour off.
   When neither archive says when the transit is to within a quarter of its duration, a TESS-only run looks for it in the uncut light curves, all epochs together, and moves t0 to where it is found ([ADR 0060](../adr/0060-find-the-transit-when-the-time-is-not-known.md)).
   `ephemeris_source='nasa'` is the earlier behaviour; `'exoclock'` never switches. ExoClock states no licence, and the
   output cites Kokori et al. (arXiv:2511.14407).
2. **Move to the data.** t0 is moved to the transit epoch nearest the data and P narrowed to the archive uncertainty (fixed if
   there is none), because a prior centred at the archive epoch let WASP-43 b land at the wrong phase.
3. **Measure it from the curves.** A mid-time for each curve is fitted with a fixed shape and a robust weighted line through
   them. When that measures the period better than the archive, the priors are centred on it with width 5 times its errors
   (with a floor). `data_ephemeris=False` keeps the archive's. HST curves are never timed (their ramps bias a time).

The run prints a line for each step, as in the [first fit](../first-fit.md). Skipped for `fit_ttv` and for `edit_priors=True`.

## Eccentricity

A transit light curve on its own cannot measure the eccentricity: what an eccentric orbit does to the duration and shape, a star of another density on a circular orbit does as well.

- **TESS only**: a circular orbit is fixed whatever the archive says, unless `fit_eccentricity=True`
  ([ADR 0039](../adr/0039-eccentricity-in-tess-only-fits.md)), except where NASA's archive has a significant eccentricity that would change a/R\* by 3% or more: then a circle is fitted all the same, with its priors moved to the circular orbit that has the same transit, and the result is converted to the archive's e and ω ([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)). A free eccentricity of 0.079 ± 0.020 for WASP-12 b (archive
  0.0447) put its a/R\* and inclination outside the published ranges; circular, both were inside.
- **With JWST, HST or your own curves**: circular when the NASA eccentricity is under 2.45 times its error, that is not a
  detection ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)). The other archives give no measured error, so with them it is fitted.
- `fit_eccentricity=True` takes the archive's priors; `False` always fixes a circular orbit. `priors()` by hand keeps the
  archive's values.

The uncertainties of a fixed-circular fit assume a circular orbit, and the run says so.

## Which archive

`firefly(archive=...)` and `priors(..., archive=...)` take `'nasa'` (the default for `firefly()`), `'eu'`, `'org'`, `'all'` (the
mean of all archives with outliers removed) or `'spearnet'`. The archives are cached in `firefly/data/` and re-downloaded when
older than 7 days; the run's first line says which were reachable. The reasons the archives were chosen are in
[ADR 0021](../adr/0021-archive-review.md) and [ADR 0024](../adr/0024-archive-plumbing.md), and
[how fifteen published fits chose their priors](../priors-in-the-literature.md) is the evidence behind the rules above.

## Starting from a fast fit (an option)

`firefly('wasp4b', prior_start='fit')` first fits the folded TESS curves in a few seconds and centres the priors on a/R\* and the inclination on the result, five times its
errors wide and never wider than the archive's. A run says what it did:

- `Priors from a fast fit of the folded curve (...)` when they were changed;
- `The fast fit of the folded curve (...) is not used: ...` when it cannot be trusted: no clear transit, two solutions that fit alike, or a result far from the archive.
  The archive's priors are then kept.

The fit is written to `fast_fit.json`. It is **off by default**: how much time it saves, and that the results stay the same, has not been tested with full fits yet ([ADR 0045](../adr/0045-a-fast-fit-sets-the-prior.md)).

## Missing values

If an archive row lacks a value (an inclination or a semi-major axis), Firefly derives it from the others where it can and
says what it derived ([ADR 0035](../adr/0035-missing-archive-values.md)). If a prior is still missing, the run stops and
waits for you to edit the priors file (the message `Missing values detected in the priors for ..., located at:`),
whatever `edit_priors` is, and continues when you enter `y`.

## Editing the priors

With `edit_priors=True` a run stops after writing the priors file and waits so that you can edit it; the edited priors
are used as they are (no ephemeris centring, no eccentricity rule). A priors file that already exists is also kept.
