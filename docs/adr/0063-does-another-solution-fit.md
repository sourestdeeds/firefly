# 0063: Does another solution fit as well?

- Status: **Proposed** (acceptance test written before the code and before any profile was computed)
- Date: 2026-12-22

## Feature
Every verdict (ADR 0049) ends with "Not tested: whether another solution fits equally well". This builds that test. After a fit, its own detrended curves are fitted again, quickly and without a sampler, at a series of fixed impact
parameters. The run can then say one of three things: the solution is the only one; solutions from b = x to y fit equally well; or another solution fits **better** than the one the sampler returned.

The case that asks for it is HD 3167 b: the same code and settings give a/R\* 4.5 to 4.9 in some runs and 2.5 to 3.2 in others (published 4.48), with the same chi-squared per point (ADR 0049).

## Scientific basis
- Gilbert 2022 (arXiv:2201.08350, id checked against the API; Section 2 and the caption of Figure 6 read from the ar5iv text, the rest skimmed). Section 2.1: "for even modestly noisy lightcurves, the ingress/egress timescale, tau, is difficult to resolve", which is what leaves b, and with it a/R\*,
  open. Figure 6: four MCMC runs of one simulated planet that differ only in the random seed, of which "each run produces a remarkably different posterior geometry"; one of them fails to explore part of the posterior, "giving the illusion of a well-behaved posterior". That is our failure, in another sampler. The paper's answer is
  umbrella sampling: sampling in windows and joining them. A profile over b is the cheap relative of it: it visits every b by force, but gives no posterior.
- Seager and Mallen-Ornelas (astro-ph/0206228, read before, `docs/literature.md`): the b, Rp/R\* and density degeneracy.
- Not read: Carter et al. 2008 (arXiv:0805.0238; downloaded, skimmed for the correlation of the parameters, nothing taken from it).
- **The thresholds have no published support.** Delta chi-squared of 1, 2.71 and 4 are the usual 68, 90 and 95% intervals of one parameter for Gaussian errors; which of them is used is decided below by our own runs.

## Method (decided before the code)
| Decision | Why | Rejected |
|---|---|---|
| Input: `fitted_lightcurves` and the results table of the run folder. Phase x P is the time from conjunction, so P and t0 are the run's | The verdict too reads the run folder only | Reading the raw curves again |
| At each b on a grid from 0 to 1 + Rp/R\*, refit Rp/R\*, a/R\* and the two limb-darkening coefficients, going out from the run's own b in both directions with the last solution as the start | A profile; the start from the neighbour follows the ridge | Free starts only (`fit_folded`): the best of nine local fits does not say what lies between them |
| **Each curve's level and quadratic baseline are fitted again at every b**, in closed form | TransitFit's detrended curve is the raw one times a constant minus a polynomial in time, so a new level and polynomial of the same order reach every curve another detrending could have given: **the detrending under the fitted model then has no influence**. How large it would be is measured (below) by leaving level and baseline as the run left them | Taking the detrended curves as they are. That is what TransitFit's own second (folded) stage does |
| Limb darkening has a Gaussian prior at the run's value with the run's error | The LDTk prior is not saved; the posterior is as narrow as the prior or a little narrower | Fixed; free |
| Chi-squared is divided by its reduced value at the best b, and by beta squared of the folded residuals if beta is above 1 (10-minute bins, as in the verdict) | Errors rescaled for scatter and red noise, so that a delta of 1 means 1 sigma as far as that can be had | Raw chi-squared: 55 Cnc e has 2.5 per point |
| **The comparison that decides includes the run's priors on a/R\* and the inclination**; the one without them is made too and reported beside it | The run claims to have sampled a posterior, prior included. A degeneracy that the prior resolves is not an error of the run, but the user should know that the prior did it | Data alone deciding: almost every shallow transit would be flagged. Prior only: hides that the archive chose the answer |
| The run's own solution is placed on the profile at its b | The values of a run are means over its posterior, and the mean of a curved ridge is off the ridge | chi-squared at the run's exact values |
| **"Other" means different by an amount that matters**: a/R\* by over 10% or Rp/R\* by over 5% (ADR 0049's definition of a fit that is far off), and by more than `n` of the run's own errors | A range inside the errors is what the errors are for | |
| **Better**: the other solution is lower by more than `B`. **As good**: it lies within `D` of the lowest | | |
| One filter, polynomial detrending of order 2 or less, no TTV fit, no exposure smearing. Any other run keeps "Not tested" | With several filters a/R\* and b are shared, and one filter at a time would call another solution possible that the other filters exclude; the WFC3 model is not a polynomial | |

## Acceptance test (written before the code)
**Data.** All saved runs under `~/DEV/firefly-runs` that `validation/verdict/features.py` reads (276 on 2026-12-22), each different fit once, that the method covers and that have a transit (b below 1 + Rp/R\*). "Far" and "near" as in ADR 0049. HD 3167 b has no row in the consensus file: 4.483, 0.017265 and 87.7 are used (`hd3167_1222/report.txt`).

**Halves.** The 18 planets in alphabetical order (as Python sorts), odd places for tuning, even for scoring. Tuning: 55 Cnc e, GJ 436 b, HD 3167 b, KOI-94 d, TrES-2 b, WASP-12 b, WASP-127 b, WASP-19 b, WASP-4 b. Scoring: GJ 3470 b, HAT-P-26 b, KELT-11 b, Kepler-7 b, TrES-3 b, WASP-121 b, WASP-18 b, WASP-39 b, WASP-43 b, and
the eight simulated PLATO planets that were found (`plato_1222/runs/B0` to `B7`), whose truth is known.

**Thresholds** are taken from `D` in {1, 2.71, 4}, `n` in {0, 1, 2, 3} and `B` in {4, 6, 9}: the set with the largest (share of far fits flagged) minus (share of near fits flagged), each averaged by planet, on the tuning half without HD 3167 b, among those that meet criterion 1 and flag at most 10% of the near fits; ties go to the strictest (smallest `D`, largest `n`, largest `B`).
They are committed before the scoring half is looked at.

1. **HD 3167 b** (tuning half, so not a prediction): of the saved runs with a/R\* under 3.5, at least 90% name a solution with a/R\* within 5% of 4.483 or beyond it as fitting as well or better; of those above 4, at least 90% name one under 3.3.
2. **Quiet where the fit is right:** of the near fits of the scoring half at most 10% are flagged.
3. **Useful where it is not:** the share flagged among the far fits of the scoring half is at least three times that among the near ones, and at least one third of those that ADR 0049 calls `no inconsistency found`. KELT-11 b's (Rp/R\* against a median set by other instruments, ADR 0049's correction) are given separately, since they are the yardstick's error.
   What is flagged of ADR 0049's 11 is listed one by one.
4. **Simulated planets:** of the PLATO fits with a/R\* over 10% or Rp/R\* over 5% from the truth at least half are flagged; the number flagged of the others is given.
5. Under 30 s for 224 curves, and nothing that goes wrong in it stops a run or changes its other results.

**If 2 or 3 is not met the code is not merged into the package**, and this ADR records why.

**Measured, not a criterion:** the size of the detrending's effect (the profile with level and baseline refitted against the one with both as the run left them), and how often the prior decides (flagged without the prior and not with it).

## Expected behaviour
```
Verdict: questionable solution.
- Other solutions fit the light curves equally well: b from 0.00 to 0.85, a/R* from 4.6 to 2.7 (this fit: b = 0.83, a/R* = 2.82).
```
and where the test was made and found nothing, no "Not tested" line for it.

## What would make this wrong
- A misfit that is common to every b (exposure smearing, spots, a wrong limb darkening, a companion's light) moves the lowest point of the profile and the run with it: the test then says "the only solution" of a wrong one. It tests the sampler and the degeneracy, not the model.
- 18 planets, most of them hot Jupiters whose ingress is well resolved: the near fits are the easy case for staying quiet.

## Amendments after the tuning half and before the scoring half was looked at (2026-12-22)
1. **Criterion 1 cannot be met as it was written, and is recorded as not met.** From a run in the wrong mode the right one is named by 6 runs of 6. From a run in the right one (a/R\* above 4) no threshold of the list names the other for 90%: at most 6 of 11 (`D` = 4). The reason is the prior: with it, the solutions under a/R\* 3.3 are 2 to 5
   higher in chi-squared than those at 4.5, so they do not fit "equally well"; by the light curves alone chi-squared changes by about 1 from b = 0 to b = 0.9 (a/R\* 4.8 to 2.3). A run that is flagged therefore prints the range of the light curves alone beside the one with the priors, and for the choice of the thresholds the second half
   of the criterion is read on that range. It had been meant to be "reported beside it" (Method), so nothing is added; but the criterion as written is failed.
2. **Taken out of the comparison:** the two injected transits (`inject_1221`: their truth is the injected planet and not the published one), the Kepler long cadence run (smeared, outside the method; it had been let through), and fits that the verdict already calls `no valid solution`, for which the test is not made.
3. The grid in b is halved three times beside the lowest point and at the edges of the range, since 0.05 is wider than the whole range of a planet with a well-resolved ingress (TrES-2 b).
4. **Seen on the way: the detrending has almost no influence.** With level and baseline held as the run left them the same runs are flagged on the tuning half but for a few at the edge. Numbers with the results.

## Thresholds, chosen on the tuning half by the rule above (committed before the scoring half was looked at)
**`D` = 4, `n` = 2, `B` = 9.** On the tuning half: 13 of 13 far fits flagged (55 Cnc e 10, KOI-94 d 3, neither with HD 3167 b), 3 of 34 near ones (all KOI-94 d). `D` = 4 is the usual 95% interval, so what is found is "cannot be told apart at 95%" and not "fits equally well", and the words of the reason say so.
The tuning far fits are of two planets only: the choice rests on little.
