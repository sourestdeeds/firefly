# 0084: A noise term for each TESS lightcurve

- Status: **Accepted as an option, off by default** (2026-12-27): criterion 1 not met, 2 to 6 met, 3 narrowly. The test below was written before the code and the runs; the owner asked for it on 2026-12-26
- Date: 2026-12-26

## Feature
`error_scaling=True` for a fit with TESS alone, as an option: TransitFit then fits one more parameter for each lightcurve, a scatter that is added to the stated errors in quadrature. Every other fit has it already. For TESS alone it is ignored at present, with a message.

## Scientific basis
- **The injections of ADR 0050** (2026-12-26): the true Rp/R\* lies within its error in 53% of the fits where 68% is right; in 45% for the four stars whose chi-squared per point is over 1.4, and in 60% for the four at about 1.
- **Hayes et al., arXiv:2103.12139** describe TransitFit's error scaling (read as ADR 0029 and `docs/literature.md` say; not read again). The limits `[1e-7, 1e-2]` of the flux are Firefly's own, from the fits with JWST.
- **ADR 0047, part 2:** on three planets with a chi-squared of about 1 the term changed neither values nor errors, and it was not adopted for want of a reason. ADR 0040: for 55 Cnc e it made the errors 1.5 times larger and left the geometry.

**How it reaches the result** (seen in the output of a trial, 2026-12-26): the term is fitted in the first stage, in batches. The points then go into the folded stage with errors made larger by it, and the final fit has no noise term of its own.

**What it cannot mend.** The term is white noise. It does nothing for noise that is correlated in time (ADR 0081), and the folded stage of TransitFit holds the baseline of each curve fixed, which leaves its uncertainty out. After the fact (ADR 0050) errors made larger by the excess scatter gave 57% for Rp/R\*, 72% for a/R\* and 76% for b. So **I expect criterion 1 to be missed**, with an improvement of about five points.

## Acceptance test (written before the code and the runs)
The 96 injections of ADR 0050 again, each with `error_scaling=True`, nlive 400, against the default arm that is there. Read with `validation/injection/reported.py`, by the medians.
1. **Honest errors:** Rp/R\* within 1 error in 58 to 78% of the fits and within 2 in at least 90%.
2. **The others do not become too cautious:** a/R\* and b within 1 error in 58 to 78%, and within 2 in at least 90%.
3. **The values are as good:** the median z of Rp/R\* is within 0.25 of zero, and the median distance of Rp/R\* and of a/R\* from the truth is no more than 5% larger than in the default arm.
4. **The verdict still sees:** a fit over 3 errors off is questioned at least twice as often as the others. (With the term the verdict does not compare the scatter with the errors, so one of its reasons goes.)
5. **The cost:** the median time of a fit is no more than 1.5 times that of the default arm.
6. With the option left alone everything is as before (dry run: the priors, the curves and the call), and mutations are caught.

**What follows:**
- 1 to 6 met: it is proposed as the default for TESS, and a scoreboard of the 14 planets decides (no planet without a transit, and the median distances no larger than those of 2026-12-25).
- 1 not met, but Rp/R\* within 1 error in at least 5 points more of the fits than now, and 2 to 6 met: it stays an option, and the owner decides whether the scoreboard is worth its 11 hours.
- Otherwise it stays an option, and the errors have to be sought elsewhere: the baseline in the folded stage is the next suspect.

**A difference that is of chance:** the 96 share the noise of eight stars. Both arms have the same injections, so the change is also given as the number of fits that move into the error and out of it.

## Result (2026-12-27; 0.72.0, 96 injections, no tracebacks; `validation/injection/report_noise_2026-12-27.txt`)
| By the medians | Rp/R\*, default | with the term | a/R\*, default | with the term | b, default | with the term |
|---|---|---|---|---|---|---|
| Within 1 error (68%) | 52.6% | **58.3%** | 60.0% | 66.7% | 68.4% | 68.8% |
| Within 2 (95%) | 84.2% | **85.4%** | 92.6% | 94.8% | 96.8% | 95.8% |
| Errors too small by | 1.34 | 1.20 | 1.12 | 1.01 | 1.00 | 0.97 |

1. **Not met.** 58.3% within 1 error is just inside the 58 to 78% asked, but 85.4% within 2 is under the 90%.
2. **Met** for both.
3. **Met, narrowly, and it was written carelessly.** The median z of Rp/R\* is -0.07. Its median distance from the truth grows by 4.4% over the 96 injections and by 4.6% over the 95 fits that are valid in both arms, which are the like-for-like comparisons; over each arm's own valid fits it is 6.4%, which would not be met. The criterion did not say which. The difference is far within chance (68% range -6 to +22%). For a/R\* the distance falls by 5%.
4. **Met.** Fits over 3 errors off are questioned 4.0 times as often as the others (7 of 9 against 17 of 87), as without the term (3.8).
5. **Met.** The median fit takes 40 minutes in place of 30, 1.32 times. For the first 40 minutes tests of the code ran beside them, so this is rather too high than too low. For 55 Cnc e it is 1.75 times.
6. **Met** (0.72.0's pull request).

**Of the 95 fits in both arms, 8 come within the error of Rp/R\* and 2 leave it;** 10 and 3 for a/R\*, 5 and 4 for b. The gain in Rp/R\* is 5.7 points (95% range with the stars drawn again: 1 to 9). It is where it was expected: the four stars with excess scatter go from 45 to 54%, the others from 60 to 63%. The errors themselves are only 6% larger in the median.

**So by the rule above it stays an option,** since 1 is not met and Rp/R\* gains over 5 points with 2 to 6 met, and whether a scoreboard of 11 hours is worth it is the owner's to say. **My advice is not yet:** the larger part of what is missing is not white noise, WASP-43 b's 42% did not move at all, and HD 3167 b's radius is still too large (6.5%). The next suspect is the baseline, which the folded stage holds fixed (ADR 0081 has code that frees it, on a branch). If that helps, the two should be judged together in one scoreboard.

**Not mended:** 55 Cnc e's three injections near the edge of the star are lost with the term as well.

## What would make this wrong
- The arm there was run with 0.69.2 and this one is run with the version that has the option. Between them no change concerns TESS alone but the copy of TransitFit (ADR 0083), which gave the same fit to the last digit.
- A noise term can also take up a misfit of the transit's shape, and hide it.
