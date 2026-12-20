# Limitations and known problems

This page collects what is known to be limited, from the pages that introduce each feature. The design records have the evidence; the
[roadmap](roadmap.md) says which of these are planned to change.

## The fit

- **No-transit fits.** A planet with precise photometry can come out with curves at the wrong flux level and an impact parameter above
  1 + Rp/R\* (a flat model). Firefly warns ([ADR 0034](adr/0034-wrong-level-curve-check.md)) but does not yet prevent it; bounding the
  normalisation constant removed it for three planets in testing, and is proposed ([ADR 0040](adr/0040-bound-the-normalisation-constant.md)).
- **Shallow planets are bimodal.** HD 3167 b lands in two different modes from the same code and settings. 55 Cnc e's geometry is still
  off after the normalisation is fixed. Repeat a run before concluding.
- **TESS-only fits have no jitter term**, so the errors can be too small (chi-squared per point of 2 to 3 was seen).
- **The uncertainties are probably too small to quote** in JWST and joint fits. Red noise is not modelled, and a fixed circular orbit is
  assumed where the eccentricity is fixed.
- **A single ephemeris** is assumed across all missions, which can be years apart; timing variations cannot be detected in a multi-mission
  fit, and `fit_ttv` is refused with other missions.
- **The window cap** (`window_phase`) is shown to help for one planet (WASP-18 b); four others showed neither harm nor benefit.

## The priors

- The 20% width of the prior on a/R\* has no published source. Whether the stellar density should replace it was examined and no change
  recommended ([ADR 0027](adr/0027-a-prior-from-stellar-density.md)).
- Archive values are often one source and can be the outlier among published values.

## The missions

- **JWST** is experimental: only the stage 3 white-light curve, approximate boxcar bandpasses for limb darkening, a polynomial baseline,
  no ramp trimming or decorrelation, MIRI untested beyond WASP-43 b, only WASP-39 b checked in detail ([JWST](guide/jwst.md)).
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
