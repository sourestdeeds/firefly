# 0047: Which half of B5 failed, the limits or the normalisation; and a jitter term on the planets that were right

- Status: **Proposed** (2026-12-21); the acceptance test below was written before any of these runs; the runs are queued unattended on the frozen 0.36.0 snapshot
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

## Decisions
None before the runs. If Part 1 criterion 1 is met: the next step is a per-curve bound with star-scaled limits as an option and then a scoreboard run, ADR 0040 and 0030 updated; if not, the bound stays on raw flux with +-1000 and the time cost of D5 is the open problem.

## Expected behaviour
No change to any user's run: these are experiments run from a patch of the transitfit options, not a Firefly option.

## Verification
By `validation/scoreboard/norm_arms.py` against the published medians (independent) and the earlier arms (regression). **Not covered:** a planet whose archive geometry is wrong; faint stars (HD 3167 b, WASP-39 b are only controls here); the multi-mission path.

## What would make this wrong
The two planets are the only ones where B5 failed and D5 worked; a rescue by E on both could be luck of two draws each (hence four runs and a D5 repeat); the fix of one planet by a limit tuned from D5's own result is not out of sample.
