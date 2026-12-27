# 0085: Is the fixed baseline of the folded stage why the errors are too small?

- Status: **Nothing is built** (2026-12-27): the stand-in did not meet its own criterion, so the test settles nothing; what there is says that the baseline matters little. The test below was written before it was run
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

## Result (2026-12-27; `validation/injection/baseline_2026-12-27.txt`)
1. **Not met.** With the baseline fixed the error of Rp/R\* is 0.93 times the run's in the median (within 10%, met), but the median is within 0.25 errors for 71% of the fits, where 80% was asked.
2. Not to be read, since 1 is not met. For the record: Rp/R\* is within 1 error in 53.7% of the fits with the baseline fixed and in 53.7% with it free.

**So by the rule above the stand-in says nothing, and nothing is built.** What can be said without it: the linear estimate, made before, gave errors 1 to 3% larger. The comparison of the two ways inside the stand-in, which does not lean on its agreement with TransitFit, gives 3% (6% in the noise arm of ADR 0084, where criterion 1 is missed as well with 74%), with as many fits coming into the error as leaving it (9 and 9). A third was needed. A night of fits with the code of the branch would settle it, and I do not advise it.

## Looked at afterwards: the noise on the length of a transit (an exploration, no test)
`quiet_depths.py` fits the depth of a transit where there is none: in the windows of the injections before anything is put in. If the noise were white and its size as stated, those depths would scatter by their errors (`quiet_depths_2026-12-27.txt`).

| Star | Injections with Rp/R\* within 1 error | Its errors too small by | False depths of a sector, over their errors |
|---|---|---|---|
| WASP-4 | 75% | 0.68 | 0.75 |
| WASP-39 | 75% | 0.71 | 0.76 |
| HD 3167 | 33% | 3.36 (its radius is biased) | 1.30 |
| TrES-2 | 50% | 1.24 | 1.34 |
| 55 Cnc | 55% | 1.72 | 1.35 |
| WASP-43 | 42% | 1.70 | 1.57 |
| WASP-127 | 50% | 1.22 | 2.78 |
| KELT-11 | 42% | 1.73 | 3.65 |

The two stars whose errors are honest are the two whose false depths are small. Among the four stars whose points scatter as they should, the order is the same in both columns, which neither the noise term (ADR 0084) nor the check for correlated noise in 10 minute bins can see: WASP-43's is 0.94 there. The rank correlation of the last two columns is 0.48, and 0.75 without HD 3167.

**What it is worth:** eight stars, 12 injections each, and the windows are those that the injections went into, so the two columns are not independent. It is a lead: **the noise on the length of a transit can be measured in the star's own data, away from the transit, and the errors made larger by it.** That needs an ADR of its own, with a test on injections in other sectors or at another phase than the one the noise is measured in.

## What would make this wrong
- The curves are saved with the baseline of the best sample. If that is far from the truth in single curves (a poor first stage), a common baseline does not see it: it stands for the average of many.
- The limb darkening's prior comes from stellar models in the run (LDTk) and is taken here as a Gaussian with the mean and the width that the run's own posterior has. It is narrow in both.
