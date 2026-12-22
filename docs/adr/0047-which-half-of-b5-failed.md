# 0047: Which half of B5 failed, the limits or the normalisation; and a jitter term on the planets that were right

- Status: **Accepted** (2026-12-22): Part 1 criterion 1 met, Part 2 met; the acceptance test below was written before any of these runs. The next step is ADR 0055
- Date: 2026-12-21

## Feature
ADR 0040's global bound on each curve's normalisation constant (D5, raw flux, detrending limits +-1000 e-/s) rescued 55 Cnc e, KELT-11 b and WASP-127 b. B5, its per-curve version on median-normalised curves with the multi-mission limits (+-1) and a +-5% bound, did not rescue KELT-11 b or WASP-127 b. **B5 changed two things from D5 together** (the convention of the curves, and the limits, from 0.08% to 4% of the flux per day to 100%), so the runs cannot say which cost the two planets their transit. This ADR separates them. It also adds, as Part 2, the missing test of the roadmap's "fit a noise term per TESS curve" row, which has been tried on one planet only (55 Cnc e: geometry unchanged, errors 1.5 times wider).

## Scientific basis
No published support is claimed for either part: these are tests of Firefly's own conventions (ADR 0030 and 0040 give the evidence so far, from runs; the mechanism of the flat-model plateau was read from TransitFit's source in ADR 0040). The jitter term is TransitFit's `error_scaling` (Hayes et al., arXiv:2103.12139, as in ADR 0029's table; not re-read for this ADR). `docs/literature.md` lists what was read before; no paper was read for this one.

## Part 1: the arms
All on the frozen 0.36.0 snapshot (`~/DEV/firefly-snap-036`), `nlive=800`, `nprocs=8`, `seed=None` (so a repeat is independent), TESS-only, the run script of ADR 0040 ported to `MultiRetrieval`. L is the D5 limit, +-1000 e-/s, as a fraction of the median flux of the star's curves (read from the D5 logs: KELT-11 b 189,773 e-/s so L = 0.00527; WASP-127 b 22,731 so L = 0.0440; 55 Cnc e 1,336,530 so L = 0.000748).
- **E** (the test): curves divided by their median, `normalise_limits` [0.95, 1.05], detrending limits +-L. It differs from D5 only in the convention of the curves (and so a per-curve instead of a global bound, equivalent at +-5%). **KELT-11 b twice, WASP-127 b twice, 55 Cnc e once, HD 3167 b twice (exploratory, criterion 6).**
- **B0**: curves divided by their median, no bound, detrending limits +-1 (ADR 0030's arm B alone, never run). Once on KELT-11 b and WASP-127 b.
- **D5R**: D5 repeated (raw flux, +-1000, global bound): once on KELT-11 b and WASP-127 b, since D5 was run once and its scatter is not known.
Reference values (one run each, ADR 0040): KELT-11 b D5 summed distance 5.5 published spreads, WASP-127 b 7.1; B5 28.4 and 151.7 (b against 1 + k: 1.13 against 1.042 and 4.05 against 1.087).

## Acceptance test (written before the runs)
1. **E rescues a planet** if both its runs fit a transit (b below 1 + Rp/R\*), and the summed distance from the published median is at most twice the larger of the two D5 runs'. **E rescues both planets** if it does so for KELT-11 b and WASP-127 b: then the +-1 limits, not the normalisation convention or the per-curve bound, cost B5 the rescue, for these two planets. The limits that follow the star's flux (ADR 0030's hypothesis) are then supported, **by two planets and four runs**, and nothing more is claimed.
2. **E fails** on a planet if either run has b above 1 + k or the distance above that bound: then the limits are not the (sole) cause for that planet, and the convention of the curves or the bound is. If E rescues one and not the other the result is reported as mixed and nothing is adopted.
3. **B0 is predicted to fail** (b above 1 + k, or a geometry beyond twice the D5 distance) on both planets, since the flat model's plateau does not depend on the curves' scale. **If B0 rescues a planet, the bound is not what rescues D5 on normalised curves** and ADR 0040's mechanism is wrong for that planet.
4. **D5R**: reported, for the scatter of the reference. If D5R fails a planet that D5 rescued, D5 itself is not reliable there and criterion 1 is read against the failing reference (it is then not "met").
5. **55 Cnc e (E, one run) is exploratory**: no criterion; reported against D5 (a/R\* 2.61 +- 0.10, i 73.3 +- 1.3) and B5 (2.74 and 2.57, i 74.9 and 72.9; published 3.52, 84.65). It does not bear on 55 Cnc e's geometry unless E moves it by more than 2 combined sigma, which would be read as a lead and not as a result.
6. **HD 3167 b (E, two runs, added before they ran; L = 0.0127 from a median flux of 78,835 e-/s) is exploratory**: no criterion. It asks whether E lands in the good mode (a/R\* near 4.5, b below 0.3) in both runs, where the unbounded run and B5 each landed there once in two (ADR 0040). Two runs cannot show that a mode never recurs and the answer is reported as such.
7. **Reading rules:** the two E runs of a planet differing by more than 2 combined sigma in a/R\* makes the pair uninformative and is reported as such; times are not clean and are not a criterion; "the same conclusion from four runs" is what the answer rests on, not one run.

## Part 2: a jitter term on the planets that were right
The roadmap row "fit a noise term per TESS curve": done when the fits keep their values within their errors and the change in the errors is reported. Arms: TESS-only, the baseline conventions (raw flux, +-1000, no bound), `error_scaling=True` with limits [1e-7, 1e-2] (as the multi-mission path), against a **fresh run of the same snapshot without it** (so the pair differs in nothing else; the earlier baselines were other versions). Planets: WASP-39 b, WASP-43 b, WASP-4 b (each fitted right in earlier runs). One run per arm.
- **Met** if, for each planet, Rp/R\*, a/R\* and i of the jitter run are within 2 combined sigma of its control (the control's own repeat scatter is about 1 sigma, ADR 0031 and 0040) **and** the errors are reported as a ratio.
- **Not met** for a planet beyond 2 combined sigma in any of the three: reported with the direction; nothing adopted from one planet.
- **Cost** (sampling time) reported, not a criterion.
- The jitter term is not adopted on these runs even if all three are met: it would change the errors of every TESS-only fit, which needs the scoreboard (ADR 0023) and a version bump.

## Results (2026-12-22; all 17 runs finished, no tracebacks; read with `validation/scoreboard/norm_arms.py`)
**Part 1.** Distances are summed published spreads, as in ADR 0040.

| Run | b (1 + k) | a/R\* | i | Distance | Bound of criterion 1 |
|---|---|---|---|---|---|
| KELT-11 b E, twice | 0.41, 0.39 (1.046) | 4.95 +- 0.09, 4.99 +- 0.08 | 85.2, 85.5 | 5.0, 6.0 | 11.6 |
| KELT-11 b D5R | 0.39 | 4.99 +- 0.08 | 85.5 | 5.8 | |
| KELT-11 b B0 | **1.72** (1.033) | 5.8 +- 1.0 | 72.8 | 45.3 | |
| WASP-127 b E, twice | 0.15, 0.17 (1.099) | 8.10 +- 0.07, 8.07 +- 0.07 | 89.0, 88.8 | 8.5, 7.1 | 14.2 |
| WASP-127 b D5R | 0.18 | 8.06 +- 0.07 | 88.8 | 6.9 | |
| WASP-127 b B0 | **3.73** (1.054) | 8.3 +- 1.5 | 63.3 | 252 | |
| 55 Cnc e E | 0.71 (1.019) | 2.76 +- 0.10 | 75.2 +- 1.2 | 175 | |
| HD 3167 b E, twice | 0.14, 0.16 (1.017) | 4.80 +- 0.48, 4.76 +- 0.50 | 88.4, 88.0 | 2.2, 3.0 | |

1. **Met: E rescues both planets**, in four runs of four. The +-1 limits, and not the normalisation of the curves or the per-curve bound, cost B5 the rescue. No curve is at a wrong level in any E run. This rests on two planets.
2. Does not apply.
3. **B0 fails on both, as predicted**: 95% and 97% of the curves at the wrong level. The bound is needed on normalised curves too.
4. **D5R repeats D5** on both (5.8 against 5.5, 6.9 against 7.1): the reference is reliable.
5. **55 Cnc e:** a/R\* 1.1 combined sigma from D5's. The geometry is still far from the published 3.52; neither the convention nor the limits is its cause.
6. **HD 3167 b:** both runs are in the good mode, as was D5's one. Bounded runs with these limits are now three of three there, against one of three without a bound; too few to say that the other mode cannot come back.
7. The pairs agree within 0.7 combined sigma in every parameter.

Coefficients beyond 90% of their limit in E: KELT-11 b none of 42, WASP-127 b one of 60 in each run, HD 3167 b one of 44 and none, 55 Cnc e 11 of 244.

KELT-11 b's Rp/R\* (0.0463) counts as 4.7 published spreads low against the median of the archive's solutions. The one TESS-only value read (Colon et al. 2020, arXiv:2005.05153) is 0.04644 +- 0.00065, which it agrees with: the distance is of the yardstick, not of the fit.

**Part 2.** The jitter run minus its control, in combined sigma, and the ratio of the errors:

| Planet | Rp/R\* | a/R\* | i | Errors, jitter / control | Sampling |
|---|---|---|---|---|---|
| WASP-39 b | +0.20 | -0.35 | -0.30 | 0.97, 0.98, 0.97 | 24 min against 39 |
| WASP-43 b | -0.19 | +0.25 | +0.28 | 0.96, 0.99, 0.98 | 2 h 19 against 2 h 14 |
| WASP-4 b | +0.63 | -0.48 | -0.37 | 1.00, 1.02, 0.97 | 2 h 29 against 2 h 36 |

**Met on all three.** On planets that are already right a jitter term changes neither the values nor the errors. Not adopted, as written above, and there is no reason shown to adopt it for TESS alone.

**Times are not clean:** a test process left over from other work used one core until the evening of 2026-12-21, so the earlier runs are slower than they would be.

## Decisions
**After the runs:** criterion 1 is met, so the per-curve bound with limits that follow the star's flux is built as an option and put to the scoreboard: ADR 0055.

None before the runs. If Part 1 criterion 1 is met: the next step is a per-curve bound with star-scaled limits as an option and then a scoreboard run, ADR 0040 and 0030 updated; if not, the bound stays on raw flux with +-1000 and the time cost of D5 is the open problem.

## Expected behaviour
No change to any user's run: these are experiments run from a patch of the transitfit options, not a Firefly option.

## Verification
By `validation/scoreboard/norm_arms.py` against the published medians (independent) and the earlier arms (regression). **Not covered:** a planet whose archive geometry is wrong; faint stars (HD 3167 b, WASP-39 b are only controls here); the multi-mission path.

## What would make this wrong
The two planets are the only ones where B5 failed and D5 worked; a rescue by E on both could be luck of two draws each (hence four runs and a D5 repeat); the fix of one planet by a limit tuned from D5's own result is not out of sample.
