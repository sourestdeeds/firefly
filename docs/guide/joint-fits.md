# Fitting several missions at once

`mission` takes a list: `mission=['tess', 'jwst']`, `['tess', 'external']`, `['tess', 'jwst', 'hst']`. Each instrument
mode (or each filter of your own curves) is one TransitFit **filter**. In a folded fit the orbital parameters P, t0, a and
the inclination are **shared** by all filters, while Rp/R\* and the limb-darkening coefficients are fitted per filter.

```{important}
**A joint fit in one TransitFit run is Firefly's own extension.** The TransitFit paper shares the orbital parameters
between JWST and HST data from a single epoch, and the SPEARNET WASP-43 b paper (A-thano et al., arXiv:2604.05907) fitted
each mission in a separate run and combined the results. A joint fit with shared orbital parameters does have a
published precedent with another code: Carter et al. (arXiv:2407.13893, Methods, "White Light Curve Analysis")
fitted seven JWST white-light curves, six NGTS curves, one TESS light curve and radial velocities in one dynesty run.
Compare a joint fit with the single-mission fits of the same planet.
```

## What changes in a multi-mission fit

| Setting | Value | Why |
|---|---|---|
| Curves | Each divided by its own median | The missions' fluxes are in different units |
| `detrending_limits` | `[[-1, 1]]`; with `level_bound`, one for each filter (below) | Wider limits let the polynomial run away on flux normalised to 1 |
| `error_scaling` | On | A fitted jitter per curve, `[1e-7, 1e-2]` |
| `ldtk_uncertainty_multiplier` | 10 when JWST or HST is present | The TransitFit paper uses 10 for all five of its systems, TESS and ground-based ones included; to apply it only to fits with JWST or HST is Firefly's choice |
| Eccentricity | Circular unless the NASA eccentricity is detected (2.45 times its error) | A transit cannot measure it ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)) |
| Curve sampling | `curve_sample` samples **within** each filter, at least one curve per filter | A filter can never be dropped |
| Plots | One density plot per filter | Scatter and cadence differ by about 10 times, so they are never pooled |

## Holding the levels

`level_bound=0.05` holds the normalisation of every curve within 5% of its median, so that a flat model cannot win ([why](sampler.md#detrending-and-normalisation)). The detrending limits then follow the curves, and each filter has its own:
for TESS 1000 e-/s as a fraction of the star's flux, for the others the coefficient that changes the flux by about 2% at the end of a curve, never over 1. The run says what they are (WASP-39 b, TESS and NIRISS):

```text
Levels: the normalisation of each curve is held within 5% of 1; detrending limits, of the flux per day: TESS +-0.222, JWST NIRISS/SOSS CLEAR;GR700XD +-0.552 (ADR 0062).
```

It is an option, off by default. **No fit of several missions has been made with it yet** ([ADR 0062](../adr/0062-level-bound-for-every-mission.md)).

## Checks specific to a joint fit

- **Fold alignment.** A folded fit with several filters writes `fold_alignment.csv` and warns about any filter more than 3
  sigma and 60 s off the ephemeris it was folded with ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).
- **Period drift.** The run warns if the data ephemeris's period is more than 3 sigma from the archive's, and if the period prior lets the furthest curve land more than a quarter of the transit duration from the ephemeris.
- **Folded batches that disagree** are reported, and the comparison is written to `batch_consistency.csv` ([ADR 0016](../adr/0016-folded-batch-consistency.md)).
- **No fold possible.** If no filter has three curves, TransitFit's `folded` mode cannot measure the period and folds the
  curves out of line (a/R\* 11.02 against 11.41 for NIRISS with G235H); Firefly fits every curve together
  (`fitting_mode='all'`) and says so.
- **Wrong level.** Curves that came out of the first stage with a median more than 5% from 1 are listed
  ([ADR 0034](../adr/0034-wrong-level-curve-check.md)).

## A single ephemeris across missions

One ephemeris is assumed for all the data, which can be years apart. TransitFit's paper warns this is inaccurate if
transit timing variations are present, and `fit_ttv` is refused with other missions. The fit itself cannot detect
them in this mode; the mid-times measured before it are kept in `mid_times.csv` and tested for a changing period ([timing variations](timing-variations.md#is-the-period-changing)).

## The first fit of every kind of data

The first fit that combined TESS, JWST, HST and ground curves (HAT-P-26 b, `examples/07_every_mission.py`) did not
converge in its shared geometry, and neither the period-drift warning nor the fold-alignment report noticed. The same
fit with the eccentricity fixed and the later ephemeris handling converged in 78.6 minutes (one run). **Compare the
shared a/R\* and inclination with each filter's own fit before using a multi-mission result.**

## Number of live points

A joint fit has 25 to 34 free parameters. The dynesty documentation suggests about 10 live points per dimension for slice
sampling, and `nlive=50` gave wrong-phase TESS and joint fits, with two identical runs disagreeing; 400 to 800 converged.
