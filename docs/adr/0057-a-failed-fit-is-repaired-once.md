# 0057: A fit that failed for a known reason is repaired, once

- Status: Accepted (criterion 2 half met: one planet failed and was repaired, the other did not fail; merged with the owner's agreement, 2026-12-22) **Since 0.66.0** its one remedy is the default (ADR 0055), so a fit is repaired only if it was made with `level_bound=False`.
- Date: 2026-12-22

## Feature
When the verdict on a fit is `do not use`, and the reason is one whose remedy has been shown to work, Firefly says so and fits the planet once more with that remedy. This is stage 4 of the roadmap. Today a user who types `firefly('KELT-11 b')` gets a fit with no transit, a verdict that says so, and has to know what to try.

**One remedy is known.** A TESS fit that lost a transit which is plainly in the data (ADR 0054) lost it to a flat model under the wide prior on each curve's level (ADR 0040); `level_bound=0.05` gave it back in five of five such runs (KELT-11 b and WASP-127 b twice each, 55 Cnc e once; ADR 0047). Other failures get no second fit.

## Scientific basis
Firefly's own runs (ADR 0040, 0047). No paper was read for this, and none is claimed. Refitting with other settings after seeing a result is a choice made on the data; it is acceptable here because what triggers it is that the model has no transit at all, not that its values are unwelcome, and because both fits are kept and named.

## Acceptance test (written before the code)
1. **On every saved run** (the zips of ADR 0049's scoring, the ADR 0047 arms, the injection trials): the rule proposes the remedy for every TESS-only fit without a transit whose transit is in the data at S/N 7.1 or more and that had no bound, and for no other fit. In particular for none that is near the published values, and not for the injection of zero depth.
2. **Two real runs of `firefly()` with nothing edited** (`nlive=800`, `nprocs=8`), KELT-11 b and WASP-127 b: the first fit fails, the second is made without asking, its verdict is not `do not use`, and its summed distance from the published values is within the bound of ADR 0047 (11.6 and 14.2 published spreads).
3. **Both fits are kept**, the failed one named as failed; the zip of the second says what was changed and why; a second fit that crashes or fails leaves the first as it was and the run says that both failed.
4. **A run whose verdict is not `do not use` is unchanged**: dry run and replayed end of a run against the release before.
5. **Never more than one repair**, and none with `repair=False`, after `edit_priors=True`, for a TTV fit, or with detrending limits, a bound or `normalise=False` given by the user.
6. Mutations of each condition fail a test.

## Results (2026-12-22)
1. **Met** (`validation/repair/replay_2026-12-22.txt`): of 199 different saved fits 18 should be repaired and are, and none of the other 181 is, among them 102 near the published values and the injection of zero depth. Four more had no transit and are not repaired, because their detrending limits were given by hand.
2. **Half met.** KELT-11 b failed (b 4.30, 20 of 21 curves at a wrong level), said so, and was fitted again by itself: a/R\* 4.95 +- 0.09, i 85.3, Rp/R\* 0.0463, 5.1 published spreads against the 11.6 allowed, `no problem found`, 75 minutes in all. **WASP-127 b did not fail**: its first fit found the transit without a bound (a/R\* 8.05 +- 0.07, i 88.7), where three
   earlier fits with the same settings had lost it. Nothing was repaired, so it says nothing of the repair. It does say that the failure is partly chance.
3. **Met** in the live run of KELT-11 b (both zips kept, `repair.json` in the second) and in tests for a second fit that crashes or fails.
4. **Met:** the dry run (three TESS planets, WASP-39 b with NIRISS) has the same inputs; tests show that a run with another verdict makes one fit and says nothing new.
5. **Met** by tests. 6. **Met:** 17 mutations, all caught.

## Decisions
- **On by default** (`repair=True`). It costs a second fit only when the first is unusable; such a first fit is short (KELT-11 b's took 5 minutes).
- **Announced.** The run says that the fit failed, what it will change and why, before the second fit; `repair.json` in the zip holds the same.
- **The failed fit's zip stays**, with `failed` in its name. Its row in `spear.csv` stays too; the last row of a planet is its latest fit.
- **Only a remedy with evidence.** Rejected: running the same settings again (nothing shows that it helps a fit without a transit), `fitting_mode='all'` when a filter was folded out of line (ADR 0016 decided against it: hours, and it is a caution and not a failure), a tighter a/R\* prior (it makes a/R\* look right by itself, ADR 0051).
- **If `level_bound` becomes the default (ADR 0055)** this remedy has nothing left to do; the mechanism stays for the next one.
- **Other missions (added 2026-12-22):** ADR 0062 says what speaks for and against the same remedy there. It is not switched on.

## Expected behaviour
```
Verdict: do not use.
...
The fit lost a transit that is in the data (S/N 143). Fitting once more with level_bound=0.05, which holds each curve's level (ADR 0057).
```
and, at the end, which of the two zips is the result.

## Verification
Criterion 1 is offline on real runs, many of which the verdict was tuned on. Criterion 2 is against published values, on planets the remedy was found on. **Not covered:** a planet never fitted before that fails; the injections (ADR 0050) may give one.

## What would make this wrong
A second fit that is wrong but passes the verdict would replace an honest failure with a confident error. The verdict misses 11 of 29 fits that are far from the published values (ADR 0049), so this can happen; the end of the run says that the result is a repaired one.
