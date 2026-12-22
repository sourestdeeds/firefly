# Limitations and known problems

This page collects what is known to be limited, from the pages that introduce each feature. The design records have the evidence; the
[roadmap](roadmap.md) says which of these are planned to change.

## The fit

- **No-transit fits.** A planet with precise photometry can come out with curves at the wrong flux level and an impact parameter above
  1 + Rp/R\* (a flat model). The run says so and its verdict is "no valid solution" ([ADR 0034](adr/0034-wrong-level-curve-check.md), [0049](adr/0049-a-verdict-on-every-fit.md)).
  `level_bound=0.05` prevents it in every case tried, for TESS alone (for other missions it is built and not tried in a fit, [ADR 0062](adr/0062-level-bound-for-every-mission.md)), and is off by default while it is compared on planets that already fit well ([ADR 0055](adr/0055-bound-each-curves-level.md)). A TESS fit that fails this way although the transit is in the data is made once more
  with it, by itself ([a failed fit is repaired once](reading-results.md#a-failed-fit-is-repaired-once)). Precise curves of your own fail the same way (all eight simulated PLATO stars of [ADR 0059](adr/0059-firefly-on-plato-like-curves.md)): give `level_bound=0.05` for those.
- **The verdict cannot see every wrong fit.** Of 29 saved fits far from the published values, 11 had no inconsistency that the run could find.
- **Long exposures in curves of your own need their `exposure`.** Without it each point is modelled as an instant. Where the points are precise and about as long as the ingress, the planet then comes out too large and its impact parameter too high: +7.7% in Rp/R\* for a simulated bright star with
  10-minute points and a 7.7-minute ingress, with no warning ([ADR 0059](adr/0059-firefly-on-plato-like-curves.md)). Give the [entry its exposure in minutes](guide/own-curves.md).
- **The reported value is the most likely sample, not the middle of the posterior.** For a shallow planet whose impact parameter is poorly known it can lie well away from the median: in eight simulated planets the reported Rp/R\* was a median of 3.4% from the truth, and the
  posterior median, computed from the same curves outside the fit, 0.9%. The asymmetric errors in `results_with_asymmetric_errors.csv` show it when one side is much longer than the other ([ADR 0059](adr/0059-firefly-on-plato-like-curves.md)).
- **The verdict's red-noise check looks at 10-minute bins** and misses noise that varies over hours, as long as a transit.
- **The depth in `Transit in the data` is a check, not a measurement**: it reads too shallow for transits near the star's limb ([ADR 0054](adr/0054-is-the-transit-in-the-data.md)).
- **For a shallow planet the reported value can sit far from the middle of its own posterior.** TransitFit reports the sample of highest likelihood, and where the light curves hardly tell the solutions apart chance decides which that is: HD 3167 b is reported at a/R\* 2.5 to 3.2 by some runs and at 4.6 to 4.8 by others, although all of
  them have the same posterior, 4.2 to 4.4 with an error of 0.5 (published 4.48; [ADR 0063](adr/0063-does-another-solution-fit.md)). The asymmetric errors in the zip show it. All of those fits started an hour from the transit, because the ephemeris was out of date
  ([ADR 0058](adr/0058-when-exoclock-no-longer-knows-the-time.md)); that was not the cause: four fits from the right time were all reported at the low end. 55 Cnc e's geometry is still
  off after the normalisation is fixed. Repeat a run before concluding.
- **TESS-only fits have no jitter term**, so the errors are too small where the curves scatter more than their errors say (a chi-squared per point of 2 to 3 was seen for 55 Cnc e,
  which makes them 1.4 to 1.7 times too small).
- **The uncertainties are probably too small to quote** in JWST and joint fits. Red noise is not modelled, and a fixed circular orbit is
  assumed where the eccentricity is fixed.
- **A single ephemeris** is assumed across all missions, which can be years apart; a multi-mission
  fit does not allow for timing variations, and `fit_ttv` is refused with other missions. The mid-times measured before the fit are tested for a changing period
  ([timing variations](guide/timing-variations.md#is-the-period-changing)), which short baselines and weak signals escape.
- **The window cap** (`window_phase`) is shown to help for one planet (WASP-18 b); four others showed neither harm nor benefit.

## The priors

- The 20% width of the prior on a/R\* has no published source. Whether the stellar density should replace it was examined and no change
  recommended ([ADR 0027](adr/0027-a-prior-from-stellar-density.md)).
- Archive values are often one source and can be the outlier among published values.

## The missions

- **JWST** is experimental: only the stage 3 white-light curve, approximate boxcar bandpasses for limb darkening, a polynomial baseline,
  no ramp trimming or decorrelation, MIRI tried on WASP-43 b only, only WASP-39 b checked in detail. The search by position (0.45) finds data of many more planets, few of which have been fitted ([JWST](guide/jwst.md)).
- **HST**: the a/R\* of the WASP-43 b fit sits 7% below the TransitFit paper's and the gap is unexplained; the five-orbit limit has no
  published support; HST in a joint fit did not converge in its first real run ([Hubble WFC3](guide/hst.md)).
- **K2** is experimental and no K2 fit has been run. **CHEOPS** has no roll-angle terms and the pipeline's errors are underestimated.
  The Kepler and CHEOPS bands come from a table with no stated origin; the CHEOPS band was not compared with a published number.
- **Survey photometry** (SuperWASP, HATNet, KELT) is not a mission; it is parked on the roadmap.

## The software

- TransitFit is a pinned fork (see [install](install.md)); updating the pin is a maintainer task.
- `firefly()` catches exceptions, so an exit code of 0 proves nothing ([checking a fit](checking-a-fit.md)).
- With `nprocs` above 1 a script that defines its own detrending model still needs `if __name__ == '__main__':`, because a worker must import it; nothing else needs to be guarded or set (0.35).
- The `firefly-tess` package on PyPI is old and depends on the unmaintained PyPI TransitFit; install from a clone.

For what differs from the code before the object-oriented rewrite, see [the legacy differences](legacy-differences.md).
