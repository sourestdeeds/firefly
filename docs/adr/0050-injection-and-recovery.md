# 0050: Injection and recovery: are the values and the errors honest?

- Status: **Accepted** (2026-12-26): run on 0.69.2, 96 injections an arm. Criterion 1 not met (the errors of Rp/R\* are too small by about a third), 2 to 5 met; acceptance test written before the runs
- Date: 2026-12-21

## Feature
Put transits of known shape into real light curves, run Firefly on them as a user would, and compare what comes out with what went in. Published values cannot say whether our errors are right: they come from other data, lean on the star, and disagree with each other (the review of 2026-12-21). Roadmap 0.5, Tier B, and criterion 3 of ADR 0049. A validation tool (`validation/injection/`), nothing in the package.

## Scientific basis
Read in the papers' own text (2026-12-21; `docs/literature.md`): **Cubillos et al. 2017, arXiv:1610.01336** judged error estimates by the share of trials whose 68% region held the injected depth, and found 45 to 65%; **Ivashtenko and Zackay 2026, arXiv:2609.23159**, that the p-values of the true radii must be uniform over simulated systems. Both are the tests used here. The choices below (where to inject, how many, the ranges) are ours.

## How
- **Real noise.** The light curves are those of eight stars Firefly has fitted (HD 3167, 55 Cnc, KELT-11, WASP-127, WASP-39, WASP-4, WASP-43, TrES-2), one sector each time, as downloaded by Firefly.
- **Where.** The transit goes in 0.3 of a period after the real one, and the archive's transit time is moved by as much, so that the pipeline cuts its windows there. With the window capped at 0.15 of the period (ADR 0037) they hold neither the real transit nor the eclipse. The star's phase curve stays in, as it would for a real planet.
- **What.** Rp/R\* uniform within 30% of the archive's; a/R\* normal about the archive's with 4.5% (ADR 0051); b uniform from 0 to 0.9; a circular orbit; quadratic limb darkening with the coefficients TransitFit fitted to that star. The model is batman's, the one TransitFit uses.
- **Everything else is `firefly()`**: the archive's values as priors (which are not the injected ones), the cutting, the ephemeris from the data, the fit, the verdict. One process, nlive 400, several injections side by side.
- **Two arms on the same injections:** the default prior on a, and `a_prior_width='star'`.

**This is not a full calibration test.** That needs the truth drawn from the fit's own priors, and drawn from ours (17 degrees of inclination) most planets would not transit. It is a test of recovery for transiting planets like these.

## Acceptance test (written before the runs)
At least 80 injections an arm. For Rp/R\*, a/R\* and b, z = (fitted - injected) / fitted error; for fits not graded `do not use`.
1. **Honest errors:** |z| < 1 in 58 to 78% and |z| < 2 in at least 90% of the fits, for each of the three. Below is overconfident, above is too cautious; either is reported with its size and is a finding, not a failure of the tool.
2. **No bias:** the median z of Rp/R\* is within 0.25 of zero, and the median fractional error within 1%.
3. **The verdict (ADR 0049, criterion 3):** `do not use` for at least 95% of the fits that find no transit and at most 5% of those within 3 errors of the truth in all three; `caution` or worse at least twice as often among fits over 3 errors from the truth in any of the three as among the others. If not, the caution rules go.
4. **The star's prior (ADR 0051):** with it, the share of fits with b within 0.2 of the truth is higher than without, on the same injections, and Rp/R\* is not worse. **Caveat:** the injected a/R\* is drawn from that very width, so this shows what the prior does when the star is right, not whether stars are right.
5. **The tool is checked first:** a transit injected with no noise added to a flat curve and read back by batman differs by under 1e-9; the real transit is outside every window; an injection of depth zero gives `do not use`.

**Amended 2026-12-24, before the two arms were run:** they are made with 0.69.2 and not 0.39.0. The default has changed since: `level_bound=0.05`, and the verdict's words (`no valid solution` for `do not use`, `questionable solution` for `caution`). The criteria read the same.

## Results (2026-12-26; 0.69.2, 96 injections an arm, no tracebacks)
**Two ways to read them.** The script scores TransitFit's highest-likelihood sample with its symmetric error (`report_best_2026-12-26.txt`), which was what a run reported when it was written. Since 0.52.0 a run reports the median with an error on either side (`reported.py`, `report_reported_2026-12-26.txt`). Both are given, and no criterion changes with the choice, except the part of 1 on a/R\* and b.

| Default arm, 95 fits | Within 1 error (68%) | Within 2 (95%) | Median z | Median offset | Errors too small by |
|---|---|---|---|---|---|
| Rp/R\*, as reported | 53% | 84% | -0.02 | -0.01% | 1.34 |
| a/R\*, as reported | 60% | 93% | +0.07 | +0.2% | 1.12 |
| b, as reported | 68% | 97% | -0.15 | -0.003 | 1.00 |
| Rp/R\*, best sample | 48% | 79% | +0.06 | +0.02% | |
| a/R\*, best sample | 56% | 88% | -0.09 | -0.1% | |
| b, best sample | 69% | 88% | -0.04 | -0.001 | |

1. **Not met.** The errors of Rp/R\* are overconfident: they would have to be a third larger for 68% of them to hold the truth. By what is reported a/R\* and b meet it; by the best sample none of the three does. With the star's prior it is the same (Rp/R\* 53 and 85%). The injections of one star share its noise: with the stars drawn again at random the 53% could be anything from 43 to 63%, which still leaves out 68%.
2. **Met** in both arms: Rp/R\* is not biased over the eight stars. **One star is:** HD 3167 b's comes out 5% too large (median z +1.4), as shallow transits do when b runs high. Without it the numbers above are 55 and 88%.
3. **Met, but for a part that was not tested.** `no valid solution` was given to 1 of 85 fits within 3 errors (none of 86 by the medians), and a fit over 3 errors off is questioned 4 times as often as the others (9 of 11 against 17 of 85; by the medians 8 of 10 against 18 of 86). No fit ended with a planet that misses the star, so whether 95% of those are recognised could not be seen (the three that broke down, below, are counted among those over 3 errors).
4. **Met.** b is within 0.2 of the truth in 96% of the fits with the star's prior and 86% without (96 and 93% by the medians), and Rp/R\* is not worse. See ADR 0051.
5. **Met.** The injected curve read back differs from the model by 1e-16, no window comes nearer to the real transit than 0.095 of the period, and a depth of zero gave `do not use` (0.39.0). One thing said above is not quite so: the windows of the planet nearest to its star reach the eclipse by 0.005 of the period.

**Looked at afterwards, so an indication and no test.** The four stars whose scatter is over 1.4 in chi-squared per point (HD 3167, 55 Cnc, KELT-11, WASP-127) have Rp/R\* within 1 error in 45% of the fits, the four at about 1 in 60%. Errors made larger by the root of that chi-squared would give 57% (Rp/R\*), 72% (a/R\*) and 76% (b): it mends some of Rp/R\* and makes the others too cautious. The rest is probably noise that is correlated in time and spots on the star (WASP-43 b has a chi-squared of 1 and still 42%).

**Three injections broke down in both arms:** numbers 17, 33 and 41, all of 55 Cnc e with the planet near the edge of the star (b of 0.88, 0.83 and 0.80), though the transit is plain in the data (S/N 38 to 59). The fits give an Rp/R\* of 0.009 to 0.017 for 0.022, in one case with errors of zero, as the sampler ended on a single point at the lower limit. All six are questioned or called `no valid solution`. So `level_bound` does not prevent every failure on the brightest stars, and a planet that crosses near the edge is the case to look at.

**The duration check misleads for shallow transits.** The duration measured from the data (ADR 0071) is right within 3% or 3 errors for 98.6% of the injections with S/N of 20 or more and b under 0.8, as was found before (`durations_2026-12-26.txt`). Under an S/N of 20, for which it was never tested but where the verdict uses it, it is right for 36%: HD 3167 b's comes out 45% too long. All eight fits it questioned there it questioned for a wrong duration. So part of what criterion 3 counts was right for a wrong reason. Leaving the check out below that limit was tried and rejected, as it would no longer find the failed fits of HAT-P-26 b (ADR 0071, amendment).

## Addendum (2026-12-28): a second set, and how far the first can be taken
ADR 0086 needed new injections: 96 of them, the same eight stars, other sectors and shapes, at phase 0.7 of the real planet, with the same code (0.69.2) and settings.

| Within 1 error (68%), within 2 (95%) | First set, 95 fits | Second, 96 | **Both, 191** | Both: errors too small by |
|---|---|---|---|---|
| Rp/R\* | 52.6%, 84.2% | 63.5%, 93.8% | **58.1%, 89.0%** | 1.24 |
| a/R\* | 60.0%, 92.6% | 71.9%, 92.7% | **66.0%, 92.7%** | 1.04 |
| b | 68.4%, 96.8% | 67.7%, 93.8% | **68.1%, 95.3%** | 1.01 |

- **The errors of Rp/R\* are too small by about a quarter, not a third.** With the eight stars drawn again, the share within 1 error of both sets lies between 51 and 65% (95%): still too small, but the first set was a poor draw of it. a/R\* and b are right.
- **The values of the second set are a little off centre:** the median z is -0.33 for Rp/R\*, +0.31 for a/R\* and -0.43 for b, past the 0.25 of criterion 2, though Rp/R\* is off by at most 1.3% for any star. Over both sets they are -0.17, +0.16 and -0.32.
- HD 3167 b, whose radius came out 5% too large, is off by 0.8% in the second set. WASP-43 b is within 1 error in 42% of its fits in both.
- **The lesson for later tests:** 96 injections from eight stars carry about 10 points of luck in the share within 1 error. A change judged on one set should be judged again on another.

The criteria of this ADR are reported as they were read on the first set; they are not re-decided on the two together.

## Addendum (2027-01-02): the errors of 0.80.0
Version 0.80.0 holds the limb darkening of a TESS fit ten times less tightly (ADR 0090). 96 of the 192 injections, numbers 0 to 47 and 96 to 143, were fitted again with it, as before (`nlive` 400), and are set beside the fits of the same 96 by 0.69.2 (`validation/injection/errors_080.py`, `errors_080_2027-01-02.txt`). A measurement, with no criteria
set beforehand.

| 95 valid in each | 0.69.2: within 1, 2 errors | too small by | 0.80.0: within 1, 2 errors | too small by |
|---|---|---|---|---|
| Rp/R\* | 57.9%, 88.4% | 1.25 | **63.2%, 91.6%** | **1.08** |
| a/R\* | 66.3%, 92.6% | 1.02 | 65.3%, 94.7% | 1.04 |
| b | 66.3%, 95.8% | 1.05 | 66.3%, 96.8% | 1.02 |

- **The errors of Rp/R\* are now too small by about 8%, not a quarter,** and the medians are no longer off centre (median z +0.05, -0.03 and +0.02).
- **Part of this was paid for:** the errors of Rp/R\* are 1.27 times as large, and its values are 1.22 times as far from the truth in the median; those of a/R\* are nearer (0.82 times). These transits were given the limb darkening of the models, which is the case that favours holding it tightly; for real stars, which differ from the models, the
scoreboard of ADR 0090 found Rp/R\* closer.
- **The two sets differ as before:** 55.3% within 1 error in the first and 70.8% in the second. With the eight stars drawn again the share of both lies between 52 and 74% (95%), so that 68% is within reach, and so is no change at all: 13 fits came within 1 error and 8 left.
- By star, 55 Cnc (36%), and KELT-11 and WASP-127 (50%) are the furthest from 68%.

## What would make this wrong
- Eight stars, all with known planets, bright and mostly quiet: not the TESS population.
- The same limb-darkening law is injected and fitted, so an error of the law itself does not show.
- Several injections share a star's sector and its noise, so they are not independent; the counts are given per star.
