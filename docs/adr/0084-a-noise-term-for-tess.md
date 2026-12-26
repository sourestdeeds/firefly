# 0084: A noise term for each TESS lightcurve

- Status: Proposed (2026-12-26): the test below was written before the code and the runs; the owner asked for it the same day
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

## What would make this wrong
- The arm there was run with 0.69.2 and this one is run with the version that has the option. Between them no change concerns TESS alone but the copy of TransitFit (ADR 0083), which gave the same fit to the last digit.
- A noise term can also take up a misfit of the transit's shape, and hide it.
