# 0086: Errors made larger by the noise on the length of a transit

- Status: **Rejected** (2026-12-28): met on the first set, and criteria 1 and 3 not met on the second, which decides. Nothing is built. The method and the test below were written before anything was measured with them
- Date: 2026-12-27

## Feature
Measure, in a star's own data away from its transits, how far the depth of a transit can be trusted, and make the error of Rp/R\* larger by that. This ADR is the test of it on fits that exist. Nothing is added to the package here.

## Scientific basis
- **Pont, Zucker and Queloz 2006 (astro-ph/0608597)**, as `docs/literature.md` records it: with noise that is correlated in time, the uncertainty of a depth is set by the scatter of means over a transit's duration, not by the errors of the points.
- **Cubillos et al. 2017 (arXiv:1610.01336)**, as recorded there: corrections of this kind help and still covered the true depth in only some 45 to 65% of trials where 68% was right. So a miss here would be no surprise.
- **ADR 0085**, an exploration: the depths a fit finds where there is no transit are larger than their errors for the stars whose errors of Rp/R\* are too small. That was seen on the 96 injections of ADR 0050, in the windows that the planets went into.

## The method (fixed before it was run)
For each injection of ADR 0050's default arm:
- **The data:** every sector of the star that the injections keep, at phases 0.55 to 0.85 of the real planet's orbit. That holds no transit and no secondary eclipse, and **none of the points in which a planet was injected** (phase 0.15 to 0.45). A run has the same data.
- **False transits:** one in every orbit, at phase 0.7, with the shape of the run's own result (Rp/R\*, a/R\*, b; the star's limb darkening), the window the run would cut, and a quadratic baseline. Its depth is fitted by least squares, as a multiple of the shape's, which is 0 in the mean if there is nothing there.
- **The factor:** `f = max(1, sqrt(median(z^2) / 0.455))`, where z is a false depth over its stated error. 0.455 is the median of z^2 for Gaussian z of unit width, so f is 1 for noise as stated. With fewer than 5 false transits f is 1.
- **The result:** both errors of Rp/R\* times f. The values are not touched.

## The test (written before it was run)
On the 95 valid fits of the default arm, by the medians (`validation/injection/transit_noise.py`):
1. **Honest errors:** Rp/R\* within 1 error in 58 to 78% of the fits and within 2 in at least 90%.
2. **Not by sheer size:** the median f is no more than 1.5.
3. **Measuring is worth it:** beside the same errors made larger by one constant, the median f, for every star. Over the eight stars, the sum of how far the share within 1 error is from 68% must be smaller with the measured factor than with the constant. **A measurement that does no better than a constant is not to be built.**

**What follows:**
- 1 to 3 met: **it is not built yet.** The 96 fits are those in which the lead was found. A second set of injections, at another phase and with other shapes, is made and read by the same criteria; only if that meets them too does an option go into the package, by an ADR of its own.
- 3 met and 1 not: recorded, with how far it gets.
- 3 not met: struck from the list.

**Reported without a criterion:** a/R\* and b with the same factor; the noise arm of ADR 0084, where the white part of the excess is counted twice; the factor of each star.

## Result on the first set (2026-12-27; `validation/injection/transit_noise_2026-12-27.txt`)
| 95 fits | Rp/R\* within 1 error (68%) | within 2 (95%) | Sum over the stars of the distance from 68% |
|---|---|---|---|
| As reported | 52.6% | 84.2% | 1.52 |
| **With the measured factor** | **65.3%** | **90.5%** | **1.06** |
| With one constant factor, 1.15 | 61.1% | 86.3% | 1.51 |

1. **Met.** 2. **Met** (median f 1.15). 3. **Met** (1.06 against 1.51).

WASP-43 b stays at 42%: its false transits at phase 0.7 are as wide as stated (f 1.02), though those at 0.3 were not (ADR 0085), so what is wrong there is not measured by this. b becomes rather too cautious (68 to 82%); the factor is for Rp/R\* alone, as written.

**Checks of the tool, not criteria:** with white noise of the stated errors in place of the flux the median f is 1.000 and the scatter of z is 0.96 over 6,320 false transits; the largest single f there is 2.18, so a factor from few transits is uncertain. One fit (55 Cnc e, a broken one) had no false transit and keeps f = 1.
**A difference from a real run:** each injection was fitted with one sector, but its factor was measured from every sector of the star. With the fitted sector alone the three results are 63.2%, 90.5% and 1.09 against 1.59, so the criteria would be met as well; 19 fits then have fewer than 5 false transits.
**The noise arm** (no criterion): 70.8% and 92.7%, but criterion 3 would fail (1.47 against 1.28): the excess of white noise is counted twice. An option built on this must not be added on top of `error_scaling` as it is.

## The second set (written before it was run)
96 new injections, numbers 96 to 191 (the same eight stars, other sectors and shapes), **put in at phase 0.7 of the real planet, with the noise measured at phase 0.15 to 0.45**, the mirror of the first set. Fitted with 0.69.2 as the default arm was, `nlive` 400. Read by criteria 1 to 3 as they stand, the constant being the median f of that set; the factor from every sector, as above, and the fitted sector alone reported. **If all three are met an option goes into the package, by an ADR of its own; if 3 fails it is struck.**

## Result on the second set (2026-12-28; `validation/injection/transit_noise_second_2026-12-28.txt`)
96 new injections at phase 0.7, the noise measured at phase 0.3; no tracebacks. (The runs were paused for four hours at the owner's wish and resumed; finished fits were kept.)

| 96 fits | Rp/R\* within 1 error (68%) | within 2 (95%) | Sum over the stars of the distance from 68% |
|---|---|---|---|
| As reported | **63.5%** | **93.8%** | 0.95 |
| With the measured factor | 79.2% | 96.9% | 1.10 |
| With one constant factor, 1.22 | 71.9% | 94.8% | **0.75** |

1. **Not met:** 79.2% is over the 78% allowed, so the errors become too cautious. 2. Met (median f 1.22). 3. **Not met:** a constant does better (0.75 against 1.10). With the fitted sector alone 72.9%, 93.8%, and 0.97 against 0.75.

**So it is struck, as written above.** What passed on the first set was in part the fit of an idea to the fits it came from, which is why the second set was asked for.

**The second finding is the larger one: as reported, these errors were far better than the first set's** (63.5% and 93.8% within 1 and 2 errors, against 52.6% and 84.2%), and would have met criteria 1 of ADR 0050 for Rp/R\*. Same stars and code; other sectors, shapes and phase. See the addendum to ADR 0050.

## What would make this wrong
- A star's noise changes between phase 0.7 and phase 0.3 (a spot, a rotation): then the factor is of another time.
- The error of Rp/R\* is not the error of a depth: the impact parameter and the limb darkening are in it too, and a factor on the whole is crude.
- HD 3167 b's radius is biased (ADR 0050), which no error can put right.
