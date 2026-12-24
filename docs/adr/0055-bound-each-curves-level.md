# 0055: `level_bound`, a bound on each curve's level with detrending limits that follow the star

- Status: Proposed (the option; the default is decided by the scoreboard runs below)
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

**The default.** The runs are queued (`~/DEV/firefly-runs/bound_1222`, read with `validation/scoreboard/bound_pairs.py`, written before them); not read yet.

## Decisions
- **An option first, off by default** (`None`), as ADR 0045 and 0051 did.
- **The owner approved the default on 2026-12-22, before the pairs were read.** It is switched on when criteria 4 and 6 are met; if a planet fails, criterion 5 holds and it stays off.
- **Changed by the owner on 2026-12-24: the default is switched on although KOI-94 d failed criterion 4**, by 1.03 where 1 is the limit, provided that WASP-18 b passes in full. The criterion is recorded as not met. What speaks for it: eight fits of KOI-94 d with the earlier default, on the same 18 curves, give a/R\* from 23.8 to 27.2 by themselves. The pair's control, 26.3, is the second highest of them; against six of the other seven the run with the bound (23.3) would have passed. It is still lower than all eight, so a small shift is not excluded.
- **`None` now means the default for the missions, and `False` turns it off** (0.63.0). It stays off with `fit_ttv`, `normalise=False`, `detrending_limits` or a baseline that is no polynomial: none of these was run with it.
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
