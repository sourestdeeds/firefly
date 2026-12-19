# 0037: Cap the per-epoch window for short periods

- Status: **Accepted** (2026-12-18): WASP-18 b and WASP-43 b checked by real fits and the other planets offline only (see What would make this wrong). **Default kept by the owner, 2026-12-19, with the caveat that its benefit is shown for one planet** (Round 6)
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
- **Shporer et al., arXiv:1811.06020** (title and abstract checked against the arXiv API 2026-12-17; **Table 2, Section 3.5 and the discussion of the results read from the PDF text on 2026-12-18**): a joint fit of TESS sectors 2 and 3 of WASP-18 b
  with a full phase curve model. Table 2: secondary eclipse f_p 341 (+17, -18) ppm; beaming A1 21.0 +- 4.5 ppm; atmospheric brightness B1 -174.4 (+6.4, -6.2) ppm; ellipsoidal B2 -190.5 (+5.8, -5.9) ppm. This is the signal the
  residuals showed with the old window (-300 ppm at +-0.5 phase where the eclipse is, structure of +-250 ppm between, i.e. the sum of the ellipsoidal and atmospheric terms of about 190 and 175 ppm). The same table gives the transit
  parameters used in Round 4 below. Not read: Sections 1 to 2 (the data and reduction) beyond what the table and Section 3.5 say, and the appendices.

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

## Round 2 (2026-12-18, pre-registered before any of these fits): does the cap generalise?
The 0.15 was chosen from WASP-18 b, and WASP-43 b was the only other real fit. The owner asked for what is needed to make it robust. Four planets the cap was never tuned on:

| Planet | Why | P (d) | 6 T14 / P | 2-min SPOC data | Published (NASA `ps`, median, spread, range, n) |
|---|---|---|---|---|---|
| WASP-12 b | hot Jupiter, a large phase curve, a window of 0.69 of the orbit | 1.09 | 0.69 | sectors 20, 43-45, 71-72 | Rp/R* 0.11755 (0.00063; 0.1119 to 0.119; 6), a/R* 3.0195 (0.044; 2.933 to 3.0675; 6), i 83.2 (0.33; 81.8 to 83.52; 10) |
| WASP-121 b | hot Jupiter, 0.57 of the orbit | 1.28 | 0.57 | 7 sectors | Rp/R* 0.12255 (0.0015; 0.12109 to 0.12454; 7), a/R* 3.7868 (0.049; 3.754 to 3.86; 9), i 88.045 (0.69; 87.557 to 89.1; 6) |
| WASP-19 b | hot Jupiter, 0.51 of the orbit, faint | 0.79 | 0.51 | 7 sectors | Rp/R* 0.1422 (0.0019; 0.1409 to 0.1519; 6), a/R* 3.553 (0.1; 3.46 to 3.656; 6), i 79.08 (0.47; 78.76 to 80.5; 9) |
| HD 3167 b | the opposite case: a shallow transit (Rp/R* 0.017), 0.43 of the orbit | 0.96 | 0.43 | sector 70 | Rp/R* 0.017265 (0.00034; 0.01692 to 0.0183; 10), a/R* 4.483 (0.22; 4.082 to 4.7; 8), i 87.695 (2.5; 83.4 to 90.2; 8) |

They were chosen from the NASA `ps` table by: a period under 1.6 d, at least six published values each of a/R*, i and Rp/R*, and 2-min SPOC data on MAST; of the 18 such planets those with the widest window against the orbit that
were not already in the scoreboard, plus one shallow planet. The published values above were computed before any fit (`ps_all.csv`, the median and the robust spread of the rows, not re-read from the papers).

**Design.** One real fit of each with the cap (the default), nlive 800, nprocs 8. The wide-window arm is not a second real fit: it is an offline re-fit of the same run's own sector light curves cut with the old window
(`validation/scoreboard/window_rule_check.py` generalised; the offline model reproduced TransitFit for WASP-18 b, WASP-43 b and WASP-4 b to 0.0002 in Rp/R*). That is cheaper than two real fits per planet.

**Criteria (each stated before the data).**
1. **The offline model is valid for the planet:** the offline re-fit with the cap agrees with the real capped fit within 3 of its errors in Rp/R*, a/R* and i. If it does not, a real fit with `window_phase=None` is run for that planet and used as the wide arm.
2. **No harm:** for each of Rp/R*, a/R* and i, if the wide arm is inside the published range the capped fit is too.
3. **Direction:** the distance from the published median in units of the published spread, summed over the three parameters, is smaller with the cap than without for at least two of the three hot Jupiters. **Clarified 2026-12-18, before any of these fits, after trying the tool on WASP-43 b** (where the cap changes nothing and the sum still differed by 1.0, because the published inclination spread is only 0.036 degrees): a difference under 1 summed spread counts as no change, so "smaller" means by more than 1.
4. **The shallow planet:** HD 3167 b's capped Rp/R* is inside its published range and its error is at most 1.5 times the wide arm's.

**What would make the cap wrong:** criterion 2 failing for any planet, or criterion 3 failing (the cap no better than the wide window on the planets it was not tuned on). A planet whose offline arm cannot be validated (criterion 1) is reported as untested for that comparison.
Also queued after these, because the cap applies to them unchecked: a joint WASP-18 b TESS plus CHEOPS fit (the CHEOPS visits are phase-curve visits), and two repeats of the WASP-18 b fit to measure its run-to-run scatter.

## Round 3 (2026-12-18): the paper's short window, read
The owner asked for the paper with the short window to be read to check the cap is suitable. The only paper in the index that states a window is Hayes et al. (arXiv:2103.12139, TransitFit); **if another paper was meant, this was not it**.
Read from the extracted PDF text (pypdf, 2026-12-18): Section 4 on the TESS fits of WASP-91 b (P 2.8 d) and WASP-126 b (P 3.3 d), and Section 2.2 on detrending. Also Section 2.4 and the detrending paragraph of the SPEARNET WASP-43 b paper (arXiv:2604.05907).
- **What the paper says.** "Since these data contain vast numbers of observations outside of transit, and there are multiple offsets and other trends within the data which cannot be modelled with a simple polynomial, we estimate the transit duration t14, assuming a circular orbit with a 90 degree inclination, using t14 = (Rp + R*) P / (a pi) (Eq. 27) and discard any data which are more than 2.5 t14 away from the mid-transit times predicted by the ephemeris" (WASP-91 b); the same for WASP-126 b. A second-order, depth-conserving polynomial per transit (Sec. 2.2, Eqs. 15-22).
  The WASP-43 b paper uses PDC TESS light curves and second-order polynomial detrending for each transit; **it states no window** (the text has no such passage).
- **What it supports.** Narrowing the window **for the reason found here**: trends outside the transit that a low-order polynomial cannot follow. A half-width of 2.5 T14 is TransitFit's own default (`window=5`); Firefly's 12 is its own (ADR 0033).
  It gives **no support for the 0.15 of the period, nor any discussion of phase curves or short periods**: its two planets have periods of 2.8 and 3.3 days, where a window of 2.5 T14 is under 0.1 of the orbit.
- **The paper's window and the cap, offline** (`validation/scoreboard/window_paper_compare.py`, `window_paper_compare_2026-12-18.txt`; the same offline re-fit as before, on the 9 baseline runs with a transit). Half-width in orbits, Rp/R*, and the distance from the published median in published spreads, summed over Rp/R*, a/R* and i:
  - **Short periods, where both narrow:** WASP-18 b old 0.499 (Rp/R* 0.09920, 13.6 spreads), cap 0.150 (0.09751, 6.8), paper 0.258 (0.09781, 8.0); WASP-43 b, WASP-4 b and TrES-3 b move 0.4 sigma or less under either window (3.6, 1.7 and 4.2 spreads for the old window; the same within 0.3 for both others). **The cap is the closer to the published values for WASP-18 b and equal elsewhere.**
  - **Long periods, where the cap does nothing:** the paper's window moves Rp/R* by +0.8 sigma for HAT-P-26 b (0.07312 to 0.07467), +1.2 sigma for WASP-39 b (0.14221 to 0.14343), +0.7 for KOI-94 d, and a/R* and i by 0.5 sigma at most. It brings WASP-39 b to the published median (4.6 to 0.6 spreads) and takes HAT-P-26 b (40 to 50 spreads) and KOI-94 d (51 to 58) away from it. **No consistent gain**; the published spreads of HAT-P-26 b and KOI-94 d are tiny (a few ppm), which makes the metric very sensitive.
- **Verdict.** The cap is suitable for the case it was made for, and consistent with the paper in kind (a narrower window because a polynomial cannot follow the out-of-transit trends); where both narrow they agree. The paper does not support adopting 2.5 T14 for every planet (the long-period results above are mixed), and it says nothing about short periods that would confirm 0.15.
  **Open:** whether a narrower window (the paper's) improves long-period planets such as WASP-39 b is a separate question that would need real fits and its own ADR; not part of this change.

## Round 4 (2026-12-18): WASP-18 b against Shporer et al.'s independent fit of the same TESS data
The owner asked for Shporer et al. to be read in full. It is an independent analysis of **the same data** (TESS sectors 2 and 3, 120 s) with a phase curve model, so it is the best check on the WASP-18 b numbers.
**Its Table 2 is the source of the "published" Rp/R* of 0.09716 used above** (the NASA `ps` median of six solutions equals it), and of b 0.318 and i 84.88; the scoreboard's other WASP-18 b values (a/R* 3.566) come from the NASA median, not from that paper.
Table 2 (Shporer et al.): Rp/R* 0.09716 (+0.00014, -0.00013), b 0.318 (+0.018, -0.019), a/R* 3.562 (+0.022, -0.023), i 84.88 +- 0.33, transit depth (Rp/R*)^2 9439 (+27, -26) ppm; e 0.0091 and omega 269 degrees **fixed** (Nymeyer et al. 2011), quadratic limb darkening **fixed** from Claret (u1 0.2192, u2 0.3127),
a uniform error per orbit, and a polynomial per orbit (up to 8 coefficients in the first orbit; Section 3.5).

| | Shporer et al. | old window (0.22.1) | distance (combined error) | capped (0.32.0) | distance |
|---|---|---|---|---|---|
| Rp/R* | 0.09716 +0.00014/-0.00013 | 0.09919 +- 0.00007 | +0.00203 (13.3 sigma) | 0.09752 +- 0.00008 | +0.00036 (2.4 sigma) |
| a/R* | 3.562 +- 0.023 | 3.394 +- 0.012 | -0.168 (6.6 sigma) | 3.487 +- 0.013 | -0.075 (2.9 sigma) |
| i (deg) | 84.88 +- 0.33 | 83.14 +- 0.14 | -1.74 (4.9 sigma) | 84.10 +- 0.16 | -0.78 (2.1 sigma) |
| b | 0.318 +- 0.019 | 0.406 | +0.088 (4.2 sigma) | 0.358 +- 0.010 | +0.040 (1.9 sigma) |
| depth (ppm) | 9439 +27/-26 | 9839 | +400 | 9511 | +72 |

- **The cap moves the fit most of the way to the independent analysis** (the distances fall by factors of 4.8 to 5.6 in Rp/R* and 2.2 to 2.3 in the others) but **does not close it**: 2 to 3 combined sigma remain in every parameter, and the depth is still 72 ppm (2.7 sigma of their error) deeper.
- **What could account for what is left, untested:** Shporer et al. fix e = 0.0091 with omega 269 degrees (Firefly's TESS-only fit has e free, 0.0002 +- 0.0023 here) and fix the limb darkening (Firefly fits it, coupled to LDTk, u1 0.235 and u2 0.263); they fit the whole orbit with a phase curve and eclipse model, where Firefly's window now ends at +-0.15 with a quadratic.
  **The eccentricity was computed, not guessed:** a batman transit with Shporer et al.'s e 0.0091, omega 269 degrees, Rp/R* 0.09716, a/R* 3.562, i 84.88 and their limb darkening, fitted with a circular orbit (the noise-free curves agree to 0.5 ppm), gives a/R* 3.5325, i 84.81 and b 0.320 with the same Rp/R*.
  So the fixed eccentricity accounts for 0.030 of the 0.075 gap in a/R* (40%) and 0.07 degrees of the 0.78 in i, and none of the gap in Rp/R*. Against that circular equivalent the capped fit is 1.8 sigma in a/R* (3.487 against 3.533) and 1.9 sigma in i (84.10 against 84.81); the Rp/R* gap (2.4 sigma) stays.
  What is left in Rp/R* (0.00036, 72 ppm of depth) is not explained by the eccentricity; the limb darkening (fitted, against fixed) and the phase-curve treatment are the remaining differences, untested.
- **The acceptance test of this ADR is unaffected** (it asked for the published spread, which the capped fit meets), but "agrees with the published value" should be read as inside the NASA range, not as agreeing with Shporer et al. within errors.

## Round 5 (2026-12-18): the out-of-sample result, three planets of four
Run as pre-registered in Round 2 (`validation/scoreboard/window_outofsample.py`; the outputs in `window_outofsample_2026-12-18.txt`). WASP-19 b is still running; the verdict below does not depend on it.

| Planet | Criterion 1 (the offline model agrees with the real fit) | 2 (no harm) | 3 (closer to the published values, summed in published spreads, capped against wide) | 4 (shallow planet) |
|---|---|---|---|---|
| WASP-12 b | met | met | **worse**: 10.5 against 8.05 | not applicable |
| WASP-121 b | met | met | **no change**: 1.21 against 1.17 | not applicable |
| HD 3167 b | met | met | not applicable (not a hot Jupiter) | **not met**: Rp/R* 0.0201 outside its published range 0.0169 to 0.0183 (the wide arm 0.0206, equally outside) |
| WASP-19 b | pending | pending | pending | not applicable |

- **Criterion 3 has failed.** It needed the cap to be closer to the published values for at least two of the three hot Jupiters. One is worse and one unchanged, so at most one of three can improve whatever WASP-19 b gives. In the words of Round 2: "What would make the cap wrong: criterion 2 failing for any planet, or criterion 3 failing". **By the pre-registered terms, the claim that the cap improves fits of planets it was not tuned on is not supported.**
- **Criterion 2 (no harm) held for all three** that have run, and the offline check of ten planets earlier showed no change beyond 0.4 sigma except WASP-18 b. What is shown is therefore: a large improvement for the one planet the cap was tuned on (WASP-18 b: Rp/R* 0.0992 to 0.0975, beta 7.9 to 1.4, and 4.2 to 13.3 sigma from Shporer et al.'s independent fit down to 1.9 to 2.9 sigma), and no demonstrated harm or benefit anywhere else.
- **HD 3167 b is a separate problem.** The fit of this shallow transit (270 ppm, one sector) gives a/R* 2.80 against a published 4.48 and an inclination of 73 degrees against 87.7, with the cap or without it; the wide arm is as far off. Its cause (a low signal-to-noise, an inclination prior 17 degrees wide and a free impact parameter) is not tested; it is an open problem for `firefly('<planet>')` on shallow planets, not a window problem.
- **Post hoc, not pre-registered, so read as hypotheses:** (a) for WASP-12 b the answer stops changing once the window is +-0.25 of the orbit or narrower (Rp/R* 0.1166 for the whole orbit, 0.1159 at +-0.35, 0.1157 to 0.1155 from +-0.25 down to +-0.09): the cap removes the dependence on the window, in the same direction as for WASP-18 b, and the published median (0.11755) lies above both arms; (b) the a/R* and inclination that put WASP-12 b outside its published ranges (3.26 and 83.97, against 2.93 to 3.07 and 81.8 to 83.5) come from the free eccentricity of a TESS-only fit (e = 0.079 +- 0.020 for a planet taken to be circular); fitted circular, offline, both arms are inside the ranges (a/R* 3.02 to 3.05, i 82.9 to 83.4). That is ADR 0020's TESS-only gap, not the window.
- **What this leaves for the owner to decide** (the ADR does not decide it): keep `window_phase=0.15` as the default (no harm found, one large benefit, the rest unchanged), make it opt-in (`window_phase=None` by default) until more planets show a benefit, or tune the value. The evidence for the 0.15 itself is still one planet.

## Round 6 (2026-12-19): WASP-19 b, and the owner's decision
WASP-19 b ran (229 minutes, ExoClock ephemeris, 209 curves, no traceback) and was read with `window_outofsample.py` (`validation/scoreboard/window_outofsample_wasp19b_2026-12-19.txt`). Published, from `ps_all.csv`: Rp/R* 0.1422 (spread 0.0019, 6 values), a/R* 3.553 (0.1, 6), i 79.08 (0.47, 9).

| Planet | Criterion 1 | 2 (no harm) | 3 (summed distance in published spreads) | 4 |
|---|---|---|---|---|
| WASP-19 b | met (all three within 3 errors) | met | **no change**: 2.45 capped against 2.71 wide (under one summed spread) | not applicable |

Real capped fit: Rp/R* 0.14536, a/R* 3.5542, i 79.459; offline capped 0.14559, 3.5475, 79.408; offline wide 0.14605, 3.5341, 79.334. Rp/R* is 1.5 spreads above the published median whichever window is used; a/R* and i are inside the published range in both arms.

- **The tally of criterion 3 is final: WASP-12 b worse, WASP-121 b and WASP-19 b unchanged, none better.** Criterion 3 was not met, and no later planet can change that for this set. What the evidence supports is unchanged from Round 5: one large benefit on the planet the value was tuned on, no harm on the four others that ran, and no demonstrated benefit on them.
- **Decision (owner, 2026-12-19): keep `window_phase=0.15` as the default.** The reasons: a whole-orbit window plainly biases short-period fits (WASP-18 b), nothing measured says the cap hurts, and an opt-in default would leave the default pipeline wrong for the planets that need it most. **The caveat travels with it: the value 0.15 rests on one planet, and the cap is not shown to improve any other.** Documentation must not say that it improves fits generally. What would change the decision: a planet where the cap moves the answer away from the published values by more than a published spread (criterion 2 failing), or a better-tuned value found on several planets.
- WASP-12 b's extra distance in Round 5 is read (post hoc) as the free eccentricity of a TESS-only fit, not the window; that is taken up as its own piece of work (ADR 0020's TESS-only gap).
