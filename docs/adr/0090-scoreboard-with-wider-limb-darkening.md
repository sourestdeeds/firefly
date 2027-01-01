# 0090: The scoreboard with a limb darkening multiplier of 10

- Status: Accepted (2027-01-01): all three criteria met, the third by a small margin
- Date: 2026-12-31

## Feature
ADR 0087 found that `ldtk_uncertainty_multiplier=10` for TESS alone gave more honest errors of Rp/R\* on injected transits and halved the failed fits, yet missed its first criterion, so the default stayed 1. The owner asks for the
direct test of the project's goal: whether the 14 planets of the scoreboard (ADR 0023) come closer to their published values with 10.

## Scientific basis
As ADR 0087: Hayes et al. (2103.12139) used 10 for all five of their systems, TESS included; Patel and Espinoza (2203.05661) measure offsets of TESS limb darkening from the models. No paper read calibrates the number.

## This is a second test, chosen after the first was read
The rule of ADR 0087 was that 10 is not made the default. This test was asked for after that result (the owner, 2026-12-31). It uses different data, real planets and published values, and its criteria are those which ADR 0087
had already written for the scoreboard which was to follow a pass. It does not change what ADR 0087 reports.

## The runs
`Queue(..., share=True)` with the 14 planets and `ldtk_uncertainty_multiplier=10`, no other setting, on a frozen 0.75.0; twice, each in a folder of its own. **With a multiplier of 1:** the two rounds of 2026-12-25 on 0.66.0 (ADR 0031).
Before these runs, `dry_run.py` on four planets showed 0.66.0 and 0.75.0 to give a fit the same priors, curves and detrending.

**A change made before round two began (2027-01-01, the owner):** round two is made with 0.77.1, which is faster (ADR 0092, 0094), and round one was made with 0.75.0. `dry_run.py` for 55 Cnc e, HAT-P-26 b and HD 3167 b with the multiplier at 10 shows the two to give a fit
the same priors and lightcurves. It is used only if the two versions agree within 1 error for WASP-43 b in ADR 0092's timing fits; otherwise round two is made with 0.75.0. The criteria are unchanged. A difference between the rounds could then be from the version as well as from chance.

## Acceptance test (written before the runs)
By `validation/scoreboard/reported.py`, on the means of the two rounds, against the targets of 2026-12-11:
1. **Every planet has a transit in both rounds.**
2. **Closer, or no further:** the middle distances of Rp/R\*, a/R\* and i are no more than 5% larger than on 2026-12-25 (1.15%, 2.05%, 0.47%): at most 1.21%, 2.15% and 0.49%.
3. **No planet gets worse** in Rp/R\*, a/R\* or i by more than 1 sigma of its distance from the target.

**What follows:** all met, 10 becomes the default for TESS (a change of behaviour, with its own version); any not met, it stays an option.

**Reported without a criterion:** the values within 1 and 2 sigma (wider errors raise these by themselves), the sizes of the errors, the verdicts.

## Results (2027-01-01; `validation/scoreboard/reported_ld10_both_rounds_2027-01-01.txt`)
Both rounds finished, with no traceback. Round one was made with 0.75.0 and round two with 0.77.1.

| Middle distance from the target | 2026-12-25 (multiplier 1) | Now (10) | Allowed |
|---|---|---|---|
| Rp/R\* | 1.15% | 0.76% | 1.21% |
| a/R\* | 2.05% | 1.91% | 2.15% |
| i | 0.47% | 0.41% | 0.49% |

1. **Met.** All 14 planets have a transit in both rounds.
2. **Met.** All three are smaller than on 2026-12-25, above all Rp/R\*.
3. **Met, by a small margin.** No planet is worse by over 1 sigma on the means. The nearest is 55 Cnc e's a/R\*, 6.8 to 7.7 sigma (20% to 24% from the target). **Round one alone had it at 8.5 sigma, which would have failed**; round two put it back.

So, as written, 10 becomes the default for TESS alone. The two rounds agree within 1 error everywhere. 44 of 56 values are within 1 sigma and 52 within 2 (42 and 50 before), and the errors are a median 1.08 times as large.

**What speaks against it, and stays so:** on injected transits (ADR 0087) the errors with 10 were still too small (57% within 1 error), and a/R\* was 6% further from the truth.

## What would make this wrong
- Wider errors make every distance in sigma smaller, which is why criterion 2 is in percent. Criterion 3 is in sigma and so is easier to meet with wider errors.
- The targets are published values, some doubtful, and several are not independent of the models' limb darkening.
- One planet can change mode from run to run, hence two rounds.
