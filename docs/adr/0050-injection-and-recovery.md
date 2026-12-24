# 0050: Injection and recovery: are the values and the errors honest?

- Status: **Proposed** (2026-12-21); acceptance test written before the runs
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

**Amended 2026-12-24, before the two arms were run:** they are made with 0.69.2 and not 0.39.0. The default has changed since: `level_bound=0.05` and circular orbits, and the verdict's words (`no valid solution` for `do not use`, `questionable solution` for `caution`). The criteria read the same.

## What would make this wrong
- Eight stars, all with known planets, bright and mostly quiet: not the TESS population.
- The same limb-darkening law is injected and fitted, so an error of the law itself does not show.
- Several injections share a star's sector and its noise, so they are not independent; the counts are given per star.
