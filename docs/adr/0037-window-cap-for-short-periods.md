# 0037: Cap the per-epoch window for short periods

- Status: **Accepted** (2026-12-18): WASP-18 b and WASP-43 b checked by real fits and the other planets offline only (see What would make this wrong)
- Date: 2026-12-17

## Feature
Firefly cuts each transit out of a sector with TransitFit's `split_lightcurve_file`, keeping data within t0 +- 0.5 t14 `window` (`window=12`: six transit durations either side). For a short period that is the
whole orbit: WASP-18 b's 224 curves each span a median 0.999 of the orbit (WASP-4 b 0.81, KELT-11 b 0.75, WASP-43 b 0.71), so each holds the secondary eclipse and the phase curve, which the per-epoch quadratic
cannot follow. WASP-18 b's TESS-only fit came out with Rp/R* 0.0992 +- 0.00007, a/R* 3.39 and i 83.1, against 0.0972 (6 published values, spread 0.0009), 3.57 and 84.95, with residuals that swing +-250 ppm (beta 7.9)
(ADR 0031, 2026-12-17). The window is now capped at 0.15 of the period either side of each transit, never below 1.5 transit durations either side, through a new argument `window_phase` (default 0.15; None keeps
`window` as given). A run that caps says so in one line.

## Scientific basis
- **Hayes et al., arXiv:2103.12139 (TransitFit)**, TESS case (lines 764-776 and 897 of the extracted text, read 2026-12-13): "data more than 2.5 t14 from the predicted mid-transit discarded". That is a window of 5 (TransitFit's own
  default), not Firefly's 12 (ADR 0033 kept 12 to tolerate an error in the predicted mid-time). **It supports a narrower window; it does not give the 0.15 of the period**, which has no published support and rests on the
  measurement below.
- **Shporer et al., arXiv:1811.06020** (title and abstract checked against the arXiv API 2026-12-17; **the body was not read**): a full orbital phase curve of WASP-18 b from TESS, a secondary eclipse 341 (+17, -18) ppm
  deep, beaming and ellipsoidal modulations. This is the signal the residuals show (-300 ppm at +-0.5 phase, structure of +-250 ppm between); the amplitudes of the modulations were not read.

## Acceptance test (written before the work)
1. **Offline, before the code** (`validation/scoreboard/window_refit.py`, `window_rule_check.py`; re-fits of each saved run's own raw curves with batman and a per-epoch quadratic, no TransitFit; with the old window it
   reproduces TransitFit's own Rp/R*, a/R* and i for WASP-18 b, WASP-43 b and WASP-4 b to 0.0002, 0.005 and 0.1 degrees): WASP-18 b moves into the published spread (Rp/R* 0.0958 to 0.1018), and **no other planet
   moves by more than 1 sigma of its own fit error in Rp/R*, a/R* or i**.
2. **A real fit**, with the capped window and nothing else changed (nlive 800, nprocs 8): WASP-18 b's Rp/R* within 3 formal errors of the offline re-fit (0.0975), a/R* and i within the published spread (3.19 to 3.58, 80.6 to 86),
   beta on the density figure below 3. WASP-43 b (the other planet with the largest change, 0.36 to 0.15 of an orbit) stays within its baseline errors (`compare.py` against the 0.22.1 baseline).
3. **The result that would make this wrong**: WASP-18 b still outside the spread with the real fit; or another planet's offline change above 1 sigma; or the cap discarding a transit that the old window kept.

## Result so far
- **Item 1: met** (`validation/scoreboard/window_rule_check_2026-12-17.txt`, 12 baseline runs, the 9 with a transit and a window that changes or not). WASP-18 b: Rp/R* 0.09920 to 0.09751 (-23 sigma of its error), a/R* 3.396 to 3.468,
  i 83.16 to 83.97. The other planets whose window the rule narrows: Kepler-7 b (0.262 to 0.15) 0.0 sigma, TrES-2 b +0.1, TrES-3 b -0.2, WASP-43 b +0.4, WASP-4 b -0.4, WASP-39 b 0.0 (a/R* and i within 0.2 sigma for all);
  the other four (GJ 3470 b, GJ 436 b, HAT-P-26 b, KOI-94 d) are not changed by the rule. 55 Cnc e, KELT-11 b and WASP-127 b have no transit in their fits and are not testable this way (ADR 0031).
- **Item 2, WASP-18 b: met** (2026-12-18, one real fit, 0.32.0, nlive 800, 280 minutes, `validation/scoreboard/window_cap_wasp18b_2026-12-18.txt`). Rp/R* 0.09752 +- 0.00008 (the offline re-fit said 0.09751; published 0.09716, range 0.0958 to 0.1018),
  a/R* 3.487 (3.195 to 3.578), i 84.10 (80.6 to 86), b 0.358, beta 1.39 (7.89 before), the folded residuals within +-30 ppm (+-250 before). The result moves 0.0017 in Rp/R*, 0.093 in a/R* and 0.96 degrees in i from the baseline, as the offline re-fit predicted.
  One run: its own scatter is not measured (ADR 0031, test C).
- **Item 2, WASP-43 b: met** (2026-12-18, one real fit, 0.32.0, the window 0.36 to 0.15 of an orbit, 135 minutes against 192 with the whole window). Rp/R* 0.15836 +- 0.00026 against the baseline's 0.15826 +- 0.00027 (+0.4 sigma, the offline re-fit said +0.4),
  a/R* 4.820 against 4.826 (-0.3 sigma), i 82.02 against 82.04, the errors 0.98 to 1.02 of the baseline's. No wrong-level warning. Its distance from the (single-band) target is unchanged.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Cap at 0.15 of the period either side | WASP-18 b re-fit: +-0.5 phase 0.09921, +-0.30 0.09802, +-0.24 0.09773, +-0.20 0.09760, +-0.15 0.09751, +-0.10 0.09735; +-0.15 and +-0.10 agree to 0.0002. **Chosen from one planet** | 0.30 (still 0.9% high); the paper's 2.5 t14 (+-0.24 of WASP-18 b's orbit: 0.09773, 0.2% above the cap, and it narrows every planet's window, not only the short periods) |
| Floor of 1.5 transit durations either side | A long transit on a short period (t14 above 0.1 P) keeps a baseline: 0.5 t14 of transit and 1 t14 beyond it each side | No floor (a baseline narrower than the transit) |
| Cap in the window argument, and `window_phase=None` restores the old behaviour | The cap is a default for a fit nobody has to tune; a planet whose longer baseline is wanted can have it | A fixed cap with no switch |
| Cap, not a phase-curve model | Adding harmonics to the baseline gives the same answer (WASP-18 b, whole orbit, three harmonics: 0.09757; eclipse masked 0.09739) but TransitFit's detrending has no such term, so a custom model would be a larger piece of work | A custom detrending model (possible later, and would let the whole orbit be used) |
| Applies to every mission that splits through `CurveSet` (TESS, Kepler, K2, CHEOPS) | One rule | TESS only. **Only TESS was checked**; Kepler, K2 and CHEOPS curves go through the same cap unverified |

## Expected behaviour
`firefly('WASP-18 b')` prints `Window: +-3.4 h (0.15 of the orbit) around each transit, not +-13.2 h: a longer one would hold the secondary eclipse and the phase curve.` and its curves are a third of the points they were.
For a planet whose 6 transit durations are under 0.15 of the period nothing is printed and nothing changes. `window_phase=None` gives the old windows. Fits of short-period planets run faster (fewer points).

## Verification
- `tests/test_window_cap.py` (13 tests): the rule on its edges (the cap, the floor, a long period, a window already narrower, None and NaN), the default in `FitConfig`, the run passing it on and printing the note once,
  and **real WASP-18 b data** (`tests/fixtures/wasp18b_tess/`, sector 2, 5 days at every 4th point): with no cap every curve spans the whole orbit, with it every curve lies within +-0.15, no epoch is lost and each keeps
  a baseline either side of the transit. Six mutations of the rule and the plumbing were each caught.
- Offline re-fits above (a regression-style check on our own earlier output, not a fit).

## What would make this wrong
The other 11 planets with a transit re-fitted for real with the cap (item 2 was run for WASP-18 b and WASP-43 b only; the others are checked offline, so a TransitFit-specific effect, such as the quadratic's detrending limits or the batches, would not show);
a transit the old window kept for a large ephemeris error and the capped one discards (the cutoff asks for data within 0.25 t14 of the predicted transit, so a mid-time wrong by more than the cap is discarded; the cap is
3.4 h for WASP-18 b, against the 2 h of the synthetic error in ADR 0033); and Kepler, K2 and CHEOPS, which were not looked at.
