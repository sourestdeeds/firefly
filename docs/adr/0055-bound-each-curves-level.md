# 0055: `level_bound`, a bound on each curve's level with detrending limits that follow the star

- Status: Accepted (the option 0.44.0; the default for TESS alone 0.66.0, by the owner's choice although criterion 4 is not met by one planet of eleven)
- Date: 2026-12-22

## Feature
TransitFit gives each curve a normalisation constant with a wide uniform prior, under which a flat model can win for a precise light curve: the fit then finds no transit (ADR 0040). `firefly(level_bound=0.05)` divides each TESS curve by its own
median, bounds the constant to within 5% of 1, and sets the detrending limits to 1000 e-/s as a fraction of the star's median flux. That is arm E of ADR 0047, which rescued KELT-11 b and WASP-127 b in four runs of four. It is the largest known
failure of `firefly('<planet>')` with nothing edited, so the aim is to make it the default.

## Scientific basis
Firefly's own runs: ADR 0040 (the mechanism, read from TransitFit's source, and the bound), ADR 0030 (the limits) and ADR 0047 (the two together). **No published support** was found for a value of either. The TransitFit paper (Hayes et al., arXiv:2103.12139) states no limit on the
detrending coefficients (ADR 0030). No paper was read for this ADR.

## Acceptance test (written before the code)
**The option**
1. With `level_bound=0.05` the pipeline gives TransitFit what arm E was given: on KELT-11 b the same curves as `KELT-11_b_E1`'s zip to 1e-9 relative, bounds [0.95, 1.05], and a detrending limit within 1% of 0.00527.
2. Without it nothing changes: dry run against 0.43.0 (default, `fit_ttv`, `edit_priors`, TESS + JWST), no difference.
3. Mutations of the median, the bound and the limit fail a test.

**The default.** Pairs of runs on one frozen snapshot, `nlive=800`, `nprocs=8`: `level_bound=0.05` against the present default, one run each, on the planets of the scoreboard (ADR 0023) that ADR 0047 did not already pair: TrES-2 b, TrES-3 b, Kepler-7 b, KOI-94 d, GJ 436 b, GJ 3470 b, WASP-18 b and HAT-P-26 b. For WASP-39 b, WASP-43 b and WASP-4 b
the option is run once against ADR 0047's control runs (0.36.0; the dry runs since show the same inputs).
4. **It becomes the default if** on every one of these eleven planets no parameter (Rp/R\*, a/R\*, i) moves away from its published median by more than 1 combined sigma of the pair, no planet that was fitted is lost (b above 1 + Rp/R\*, or a curve at a wrong level), and the four planets of ADR 0047 stand as they are.
5. **It does not if** any planet fails 4. A failing planet is repeated once in both arms, since one run proves little; if the repeat passes, the planet counts as undecided, the result is reported as mixed, and the option stays off.
6. The sampling times are reported; the default is not adopted if the total over the eleven is more than twice the present one.

**Amended 2026-12-22, before any of these runs had started (agreed with the owner): the planets with many transits are capped at 32 of them.** TrES-2 b, TrES-3 b, WASP-4 b, WASP-43 b and WASP-18 b are run in both arms with `curve_sample` set for 32 curves and `seed=1`; the two arms were checked to get the same curves. That is about
8 batches, one for each process, so a fit takes one round of batches and not four to seven. WASP-4 b and WASP-43 b therefore get a control of their own instead of ADR 0047's. The errors of a capped fit are about twice as wide or more, so a small shift is harder to see; WASP-18 b, which has the most transits, is therefore run in full in both arms as well, last, and **has to pass in full
before the default changes**. Criterion 4 reads the same for all of them, and criterion 6 is read over the pairs that were run. The six other planets are not capped. This makes 23 fits instead of 19, and shorter ones.

## Results
**The option (2026-12-22).** 1. **Met:** on KELT-11 b the 21 curves are those of arm E's zip with no difference at all, the bounds are [0.95, 1.05] and the limit is 0.005269. 2. **Met:** the dry run against 0.43.0 (three TESS planets in three modes, WASP-39 b with NIRISS) shows the same inputs; the
one difference is where the console wraps a line that holds a longer folder name. 3. **Met:** ten mutations, all caught.

**The default (2026-12-24, `validation/scoreboard/bound_pairs_2026-12-24.txt`).** Values with the bound against those without it, and how far each moved away from the published median in combined errors (negative is nearer):

| Planet | Rp/R\* | a/R\* | i | Most moved away |
|---|---|---|---|---|
| HAT-P-26 b | 0.0733, 0.0727 | 11.63, 12.43 | 87.04, 87.59 | +0.40 |
| GJ 3470 b | 0.0757, 0.0753 | 14.44, 14.67 | 89.32, 89.85 | -0.58 |
| GJ 436 b | 0.0827, 0.0825 | 13.61, 13.71 | 86.44, 86.48 | +0.40 |
| **KOI-94 d** | 0.0722, 0.0712 | **23.35, 26.27** | 88.70, 89.33 | **+1.03** |
| Kepler-7 b | 0.0801, 0.0799 | 7.06, 7.05 | 86.36, 86.34 | +0.02 |
| TrES-2 b, 32 curves | 0.1252, 0.1256 | 7.98, 7.94 | 83.99, 83.94 | +0.47 |
| TrES-3 b, 32 curves | 0.1620, 0.1616 | 5.93, 5.95 | 81.88, 81.92 | +0.21 |
| WASP-4 b, 32 curves | 0.1520, 0.1519 | 5.35, 5.38 | 87.65, 87.89 | +0.31 |
| WASP-43 b, 32 curves | 0.1575, 0.1576 | 4.86, 4.84 | 82.19, 82.16 | +0.14 |
| WASP-39 b | 0.1422, 0.1416 | 11.53, 11.63 | 87.90, 88.01 | -0.21 |
| WASP-18 b, 32 curves | 0.0971, 0.0972 | 3.526, 3.520 | 84.75, 84.63 | -0.13 |
| WASP-18 b, all 224 | 0.09751, 0.09749 | 3.4910, 3.4911 | 84.15, 84.16 | +0.25 |

- **Criterion 4 is not met:** KOI-94 d's a/R\* moved away by 1.03, where 1 is the limit. The ten others pass, and so does WASP-18 b in full. No planet lost its transit.
- **Criterion 5: mixed.** The repeat of KOI-94 d passes: a/R\* 24.48 with the bound and 24.78 without, Rp/R\* 0.0718 and 0.0717, i 88.91 and 88.98, the most moved away +0.11. So the planet is undecided and the result mixed, and by this criterion the option would stay off; the owner had decided otherwise before the repeat was read (see Decisions). The two runs without the bound differ by 1.49 in a/R\* from each other, about half of the 2.92 between the arms in the pair that failed.
- **Criterion 6 is met:** 6.7 hours of sampling against 7.7, a ratio of 0.87.

**Seen on the way:** all four fits of WASP-18 b have 9 to 14% of their detrending coefficients at the limit, with the bound and without. 1000 e-/s may be too narrow for this star. Not looked into.

## Decisions
- **An option first, off by default** (`None`), as ADR 0045 and 0051 did.
- **The owner approved the default on 2026-12-22, before the pairs were read.** It is switched on when criteria 4 and 6 are met; if a planet fails, criterion 5 holds and it stays off.
- **Changed by the owner on 2026-12-24: the default is switched on although KOI-94 d failed criterion 4**, by 1.03 where 1 is the limit, provided that WASP-18 b passes in full. The criterion is recorded as not met. What speaks for it: eight fits of KOI-94 d with the earlier default, on the same 18 curves, give a/R\* from 23.8 to 27.2 by themselves. The pair's control, 26.3, is the second highest of them; against six of the other seven the run with the bound (23.3) would have passed. It is still lower than all eight, so a small shift is not excluded.
- **`None` now means the default for the missions, and `False` turns it off** (0.66.0). It stays off with `fit_ttv`, `normalise=False`, `detrending_limits` or a baseline that is no polynomial: none of these was run with it.
- **The repair (ADR 0057) now applies only with `level_bound=False`**, since its one remedy is already in use otherwise.
- **One limit for the star, not one for each curve.** TransitFit takes one pair for each detrending model. The star's flux is the median over its curves of each curve's median.
- **1000 e-/s is kept as the number to scale.** It is the present limit, and it is what the runs tested; nothing says that it is the best one.
- **`detrending_limits` still overrides**, and is then a fraction of the flux per day, as in a fit of several missions.
- **TESS alone.** With other missions the option is ignored and the run says so: their curves are already normalised, with limits of +-1, and that combination with a bound is the one that failed (B5). Whether those fits need it is open. **Added 2026-12-22:** ADR 0062 makes it an option for them, with limits that follow the length of the curves.
- **Rejected:** a bound on raw flux round the median of all curves (D5). It works, and breaks when sectors differ by more than the bound (ADR 0040, arm D1).

## Expected behaviour
One line in the run: `Levels: each curve divided by its median, its normalisation held within 5% of 1, detrending limits +-0.00527 of the flux per day (ADR 0055).` The curves in the zip are then in units of their median.

## Verification
Criterion 1 is a regression check against our own runs; 4 is against the published medians. **Not covered:** stars whose flux changes by more than the bound inside one window (a flare, a grazing companion's eclipse).

## What would make this wrong
Eight new planets, one pair each, cannot show a rare failure. The planets that need the bound were found by failing without it, so its benefit is shown on the planets it was made for.
