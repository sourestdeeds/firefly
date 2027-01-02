# Limitations

No fit should be used without understanding where it may be wrong. This page collects the known limitations of Firefly, and [the roadmap](roadmap.md)
describes which of these are planned to be improved.

## The fit

### The transit can be missed

For very precise data, a fit can finish with a flat line instead of a transit. The lightcurves are then at the wrong level, and the impact parameter is
above 1 + Rp/R\*. This is recognised by the verdict, `no valid solution` ([ADR 0034](adr/0034-wrong-level-curve-check.md)).

Setting `level_bound=0.05` prevented this in every published planet it was tried on with TESS, and it is the default for all fits which include TESS
([ADR 0055](adr/0055-bound-each-curves-level.md), [ADR 0062](adr/0062-level-bound-for-every-mission.md)). It is not used with `fit_ttv`, and must be set by the
user for fits without TESS. It does not prevent every failure. When transits near the edge of the star were added to the data of 55 Cnc, three of them were still
lost ([ADR 0050](adr/0050-injection-and-recovery.md)).

The same problem occurs with precise lightcurves provided by the user. It affected all eight stars in a test using simulated PLATO data
([ADR 0059](adr/0059-firefly-on-plato-like-curves.md)), so `level_bound=0.05` is recommended for these.

### A shallow transit can be questioned without cause

The duration of the transit in the data is used to check the fit. For HD 3167 b, with an S/N of around 9, the duration was often measured incorrectly, and some
fits were questioned as a result ([ADR 0050](adr/0050-injection-and-recovery.md)).

### Not every wrong fit is recognised

Of 29 fits which were far from the published values, 11 showed no sign of a problem ([ADR 0049](adr/0049-a-verdict-on-every-fit.md)). The check for
correlated noise uses 10 minute bins, and so will miss noise which varies over several hours, a similar length to a transit.

### The errors are probably too small

- In two tests, in which 192 transits of a known size were added to real TESS data, the true Rp/R\* was within the error in 58% of the fits, where 68% is
  expected. The errors on Rp/R\* should therefore have been around a quarter larger.
  Since version 0.80.0, which allows the limb darkening more freedom, this has improved: on 96 of the same planets, the true Rp/R\* was within
  the error in 63% of fits, and the errors need to be around a tenth larger. As only eight stars were used, these figures are themselves
  uncertain. The errors on a/R\* and the impact parameter are as expected
  ([ADR 0050](adr/0050-injection-and-recovery.md)).
- Correlated noise is not included in the model.
- Where the eccentricity is fixed at 0, the errors assume that the orbit is circular.
- By default, fits which use only TESS do not allow for additional scatter. This can be enabled with `error_scaling=True`, which corrects only part of the
  problem ([ADR 0084](adr/0084-a-noise-term-for-tess.md)). For 55 Cnc e, which has a chi-squared per point of 2 to 3, the errors are too small by a
  factor of 1.4 to 1.7.

For JWST and joint fits in particular, the errors should not be quoted.

### Small planets depend on the prior

If the lightcurves contain little information, as for HD 3167 b, then a/R\* and the inclination are mostly determined by the priors. A result close to the
archive value may therefore only be repeating it. To check for this, compare the error with the width of the prior, as is done by the verdict.

Before version 0.52.0, the reported values for these planets were also unreliable. Six fits of HD 3167 b gave an a/R\* of 2.5 to 4.8, although the median of
the posterior was 4.2 to 4.4 each time, with an error of 0.5. The published value is 4.48 ([ADR 0063](adr/0063-does-another-solution-fit.md)). The median is
now reported instead ([ADR 0065](adr/0065-report-the-middle-of-the-posterior.md)), though the verdict and the fitted curves still use the best sample.

The geometry of 55 Cnc e remains wrong, with an a/R\* of 2.7 against 3.52. In this case the lightcurves themselves favour the incorrect value, and the reason
is not known.

### Long exposures must be stated

If the exposure of the user's own lightcurves is not given, each point is assumed to be instantaneous. The planet will then appear too large, and its impact
parameter too high, without any warning. For a simulated bright star with 10 minute exposures and a 7.7 minute ingress, Rp/R\* was too large by 7.7%
([ADR 0059](adr/0059-firefly-on-plato-like-curves.md)). To avoid this, provide the [exposure](guide/own-curves.md#long-exposures).

### A single ephemeris is used

All missions share the same period and t0, even if the observations are years apart. Timing variations are not included in the fit, and `fit_ttv` can only be
used with TESS. The transit times are tested for [a changing period](guide/timing-variations.md#is-the-period-changing), but a small change, or one over a
short time, will be missed.

### The length of data kept around each transit

The limit set by `window_phase` has been shown to improve one planet, WASP-18 b. Four others showed neither an improvement nor any harm.

### The radius from TESS

Han et al. (2025, arXiv:2506.19985) found that published values of Rp/R\* which make use of TESS are 6% too small on average. To
see whether this applies to Firefly, we compared its fits of 21 planets with papers published in or before 2018, prior to the first data
from TESS. The median difference was −0.7 ± 0.6%, and so there is no sign of the same problem
([ADR 0073](adr/0073-are-our-tess-radii-low.md)). Only KELT-11 b differed by more than 5%, and is 10% smaller. These are bright and well
studied planets, however, so this may not hold for those discovered by TESS.

### The depth shown before the fit

The value given by `Transit in the data` is a check, and not a measurement. It is too small for transits close to the edge of the star
([ADR 0054](adr/0054-is-the-transit-in-the-data.md)).

## The priors

- The 20% width of the prior on a was not taken from a published source. Using the density of the star instead was considered, but not recommended
  ([ADR 0027](adr/0027-a-prior-from-stellar-density.md)).
- Each archive value is often taken from a single paper, which may disagree with the others.

## The missions

- [JWST](guide/jwst.md) is experimental. Only the white-light curves are fitted, with approximate filters and a polynomial baseline, and there is no correction
  for ramps or movement on the detector. Only WASP-39 b has been checked in detail, and MIRI has only been tried on WASP-43 b.
- [HST](guide/hst.md) gives an a/R\* for WASP-43 b which is 7% below that of the TransitFit paper, for an unknown reason. The limit of five orbits is not
  supported by published work. The first joint fit to include HST did not converge.
- [K2](guide/kepler-k2-cheops.md) is experimental, and has not yet been used in a fit.
- [CHEOPS](guide/kepler-k2-cheops.md) is not corrected for changes with roll angle, and the errors on its data are too small. The Kepler and CHEOPS filters were
  taken from a table which does not state its origin, and that of CHEOPS has not been compared with a published value.
- Ground-based surveys, such as SuperWASP, HATNet and KELT, are not included.

## The software

- Errors during a fit are saved rather than raised, so a script can appear to succeed without a result, as described in
  [checking a fit](checking-a-fit.md).
- A script which defines its own detrending function will use a single process, unless `nprocs` is given. In that case it must also be placed within
  `if __name__ == '__main__':`.
- Firefly makes use of its own version of TransitFit, which is included with it. The `firefly-tess` package on PyPI is out of date, and should be removed
  before Firefly is [installed](install.md).

The differences from the code before it was rewritten are listed in [the legacy differences](legacy-differences.md).
