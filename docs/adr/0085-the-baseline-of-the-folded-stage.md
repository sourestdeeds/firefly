# 0085: Is the fixed baseline of the folded stage why the errors are too small?

- Status: Proposed (2026-12-27): the test below was written before it was run
- Date: 2026-12-27

## The question
In a folded fit TransitFit takes out the level and the quadratic baseline of each curve, as the first stage found them, folds the curves and fits them once more. The last fit takes the baseline as known, so its uncertainty is in no error. ADR 0050 found the errors of Rp/R\* too small by a third, and ADR 0084 that a noise term mends only part of that. This was named there as the next suspect.

For transits that are sampled alike, the errors that the baselines leave in the folded curve are those of one level and quadratic fitted to all of its points. So a single free baseline in the last stage, integrated out, would put them right. ADR 0081's branch has code for it.

**An estimate made before this was written says that it matters little:** linear errors for the 96 injections, with white noise and the windows of the runs, grow by 1 to 3% for Rp/R\* if the baseline is free, since the impact parameter and the limb darkening leave far more room than the baseline does. The estimate takes the posterior as Gaussian, which it is not near b = 0. So the question is asked of the data before any code is written or a night of fits is spent.

## Scientific basis
Integrating out parameters that enter linearly: van Haasteren and Levin 2013 (arXiv:1202.5932), as `docs/literature.md` records it. No paper read measures what a fixed baseline does to the errors of a transit.

## The test (written before it was run)
The folded curves of the 95 valid fits of ADR 0050's default arm, as the runs saved them, are fitted again outside Firefly (`validation/injection/baseline.py`): Rp/R\*, a/R\*, the inclination and the two limb darkening parameters, with the priors of the run, sampled with dynesty; once with the baseline fixed at 1 and once with a level, a slope and a quadratic term integrated out.
1. **The stand-in is good enough:** with the baseline fixed, the error of Rp/R\* is within 10% of the run's in the median, and the median within 0.25 errors for at least 80% of the fits.
2. **It matters** if with the free baseline Rp/R\* is within 1 error in at least 5 points more of the fits than with the fixed one.

**What follows.** 1 and 2 met: the code is brought from the branch, as an option, and the 96 injections are run with it. 1 met and 2 not: nothing is built, and the baseline is struck from the list. 1 not met: the stand-in says nothing.

Reported as well, without a criterion: the same for a/R\* and b, for the noise arm of ADR 0084, and by star.

## What would make this wrong
- The curves are saved with the baseline of the best sample. If that is far from the truth in single curves (a poor first stage), a common baseline does not see it: it stands for the average of many.
- The limb darkening's prior comes from stellar models in the run (LDTk) and is taken here as a Gaussian with the mean and the width that the run's own posterior has. It is narrow in both.
