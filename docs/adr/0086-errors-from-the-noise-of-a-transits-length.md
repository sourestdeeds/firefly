# 0086: Errors made larger by the noise on the length of a transit

- Status: Proposed (2026-12-27): the method and the test below were written before anything was measured with them; the owner asked for the test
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

## What would make this wrong
- A star's noise changes between phase 0.7 and phase 0.3 (a spot, a rotation): then the factor is of another time.
- The error of Rp/R\* is not the error of a depth: the impact parameter and the limb darkening are in it too, and a factor on the whole is crude.
- HD 3167 b's radius is biased (ADR 0050), which no error can put right.
