# 0040: Bound each curve's normalisation constant to the data's level

- Status: **Proposed** (2026-12-19): the mechanism is read from TransitFit's code and checked against the saved runs; the test below was written before the runs. The runs (Results) met criteria 1 and 2 and failed 3 for 55 Cnc e and 4 for two planets; the owner has not decided
- Date: 2026-12-19

## Feature
TransitFit fits a multiplicative normalisation constant `norm` for every curve, with a uniform prior from `0.5 / max(flux)` to `1.5 / min(flux)` (`LightCurve.estimate_normalisation_limits`, read in the installed 4.3.0): about 0.5 to 1.5 times the data's own level, for every star. Firefly leaves it alone. The proposal is to bound it to a few percent around the level of the data (`normalise_limits`), because for a star whose photometric precision is better than a few percent of that range a fit can fail in a way that returns a geometry with no transit (b above 1 + Rp/R\*, ADR 0031) and curves at the wrong level (ADR 0034), with nothing wrong in the data.

## What is known (ADR 0031, "Finding during test A", read again)
- Every run that fitted no transit had many curves at a wrong level (a median more than 5% from 1) and every run with a transit had none (20 runs, later 78: 1,213 wrong-level curves, all with a flat fitted model).
- In `_likelihood.find_likelihood` a curve whose model is flat (every point within 1e-7 of 1) adds **1e7 to chi-squared instead of the chi-squared of the data**: a constant, independent of `norm` and the detrending coefficients. A planet that misses the star (b above 1 + k) therefore sits on a plateau of log-likelihood -5e6 per curve.
- Open then: why a failing batch ends on the plateau. ADR 0031 rejected two candidates (that a transit model with badly drawn detrending coefficients is worse than 1e7; that every live point starts on the plateau).

## The mechanism proposed here (a calculation, not yet a test)
ADR 0031 drew the detrending coefficients at random but not `norm`. A transit model with `norm` drawn from its prior, 0.5 to 1.5 times the level, is off by a fraction d of the flux, and its chi-squared for a curve of N points of relative precision s is about N d^2 / s^2. That is **below the plateau's 1e7 only if d is smaller than sqrt(1e7 s^2 / N)**. For 55 Cnc e (s = 94 ppm, N = 530 points) that is **1.3%**: a transit-model draw beats the plateau only if `norm` is within 1.3% of the truth on every curve of the batch, a needle of about 2.6% of the prior's width per curve, so for a batch of four curves 5e-7 of the prior; 800 live points do not find it, the likelihood of the non-transit region is constant, and the sampler stays on the plateau with `norm` and the detrending coefficients returned at their prior. For a faint star (WASP-4 b, s = 2.9e-3) the tolerance is 33% and the transit region is easy to find.

In-sample check on the saved runs (all TESS-only, one curve per epoch; s is the median of Flux_err / Flux over the curves, N the median number of points; "wrong" is the share of a run's curves whose fitted, detrended median is more than 5% from 1; planets with several runs show the range):

| Planet | s (ppm) | N | tolerance sqrt(1e7 s^2 / N) | curves | wrong-level share |
|---|---|---|---|---|---|
| 55 Cnc e | 94 | 530 | 1.3% | 122 | 0.62 to 0.82 (3 runs) |
| KELT-11 b | 255 | 2518 | 1.6% | 21 | 0.86 |
| WASP-18 b | 538 | 678 | 6.5% | 224 | 0 (2 runs; a 1% deep transit) |
| WASP-127 b | 879 | 1566 | 7.0% | 30 | 0.20 |
| GJ 436 b | 461 | 362 | 7.7% | 14 | 0 |
| HD 3167 b | 412 | 207 | 9.0% | 22 | 0 |
| GJ 3470 b, HAT-P-26 b, TrES-2 b, WASP-121 b, KOI-94 d, WASP-39 b, WASP-43 b, WASP-4 b, Kepler-7 b, WASP-12 b, TrES-3 b, WASP-19 b | 1065 to 4728 | 170 to 2299 | 15% to 70% | 3 to 209 | 0 in every run |

Every run below about 7% fails and every run above 7.7% is clean, with WASP-18 b (6.5%, a deep transit) the one clean run below. The ordering was found after the runs, from numbers already on disk: it is **evidence for the mechanism, not a test of it**.

## Scientific basis
**None published; no paper was used.** The prior range of `norm` and the flat-model branch are read from TransitFit's code (4.3.0 as installed, and the pinned fork's `_likelihood.py` per ADR 0031); the TransitFit paper (Hayes et al., arXiv:2103.12139) was not re-read for this ADR and its normalisation constant's limits are not recorded here. The calculation above is arithmetic. No paper was found for or against bounding the constant: that is a gap in the evidence, not a negative finding.

Buchner's review of nested sampling (arXiv:2101.09675, read 2026-12-19, section 4.3) states the general form of the mechanism: a narrow, high spike on a wide slab "will likely go undetected if it is smaller than V_i/N", and likelihood plateaus "can cause problems in nested sampling" because live points with exactly equal likelihood have no ordering (section 4.5.2). Here the needle is about 5e-7 of the prior for a four-curve batch of 55 Cnc e and N is 800, so 1/N is 1.3e-3: the needle is some thousand times smaller than the sampler can resolve. That agrees with the mechanism and is not a test of it.

A further source, skimmed by a subagent and partly checked (`docs/literature.md`): the Manchester thesis of Priyadarshi (2025), whose Chapter 4 reproduces the TransitFit paper. It explains why a normalisation constant is fitted next to a polynomial with no 0-th order term (their degeneracy, p. 116) and says that raising the dimensionality of the parameter space "leads to instability in the nested sampling routines and can lead to inaccurate results" (p. 118), which is the general form of the failure studied here (one constant per curve, and four curves a batch). It gives **no bounds** for the constant. The two statements are consistent with the mechanism above and do not test it.

## Acceptance test (written before the runs that decide it have finished)
Arms, each one TESS-only fit of the same planet, nlive 800, 8 processes, the 0.34.2 snapshot, the only change `normalise_limits = [(1 - t) / f, (1 + t) / f]` with f the median flux of the star's curves: **D5** t = 0.05, **D1** t = 0.01 (55 Cnc e and KELT-11 b only). Planets: 55 Cnc e and KELT-11 b (the two with tolerances under 2%), WASP-127 b (7%), HD 3167 b (9%), and WASP-39 b as a clean control. The baseline arm A is the existing runs (55 Cnc e: five fits across ADR 0031 and this week; HD 3167 b: one, with a second being repeated).
- **Right:** (1) in D5, no curve of 55 Cnc e, KELT-11 b or WASP-127 b is more than 5% from 1, and each of them fits a transit (b below 1 + k); (2) on WASP-39 b, and on HD 3167 b where the mechanism predicts nothing, Rp/R\*, a/R\* and i move by less than the larger of one combined sigma and the known scatter (ADR 0031, test C); (3) for 55 Cnc e and KELT-11 b the answer is closer to the published medians than the baseline's (`ps_all.csv`, in published spreads); (4) the sampling time is no more than twice the baseline's.
- **Wrong if:** a failing planet still has wrong-level curves with the bound (then the needle is not the mechanism, or not all of it); or a planet that fitted a transit moves away from the published values by more than the criterion; or the bound excludes the data's level (a curve whose fitted `norm` is at a bound: reported, with the planet, as a sign that the bound is too tight).
- **Prediction that could fail:** HD 3167 b, whose tolerance (9%) is above the others' and whose curves are all at level, is **not** rescued by D5. Its failure (a/R\* 2.8 against 4.5, i 73 against 87.7) has some other cause, to be studied separately (roadmap item 1).
- If D5 leaves 55 Cnc e failing and D1 does not, the number is chosen from D1 and the planets between; if both fail, this ADR is wrong about the mechanism and is withdrawn.

## Results (2026-12-19; read with `validation/scoreboard/norm_arms.py`; the baseline repeats of 55 Cnc e and HD 3167 b were still running)
All arms: TESS-only, the 0.34.2 snapshot, nlive 800, 8 processes, `normalise_limits` the only change. A is the unbounded baseline (for 55 Cnc e and HD 3167 b a 0.34.2 run of this week; for KELT-11 b and WASP-127 b the **0.22.1 and 0.24 runs of ADR 0023**, the only ones on disk, so their code is older and the comparison is looser; WASP-39 b the same). D5 and D1 bound `norm` to +-5% and +-1% of 1/f, f the median flux of **all** the star's curves. "Spreads" are published spreads of `ps_all.csv` (for KELT-11 b's inclination and WASP-39 b's Rp/R\* the published spread is 0 and half the range is used, which the script prints).

| Planet, arm | wrong-level curves | transit fitted (b against 1 + k) | Rp/R\* | a/R\* | i | summed distance | first-stage sampling |
|---|---|---|---|---|---|---|---|
| **55 Cnc e** (pub. 0.0187; 3.52; 84.65) A | 0.72 of 122 | no (2.25) | 0.0214 +- 0.0053 out | 3.92 +- 0.66 out | 55.0 +- 9.2 out | 107 | 22 min |
| D5 | **0.00** | **yes (0.75)** | **0.01956 +- 0.00019 in** | 2.61 +- 0.10 out | 73.3 +- 1.3 out | **211** | 59 min |
| D1 | 0.00 (forced) | no sense: a/R\* 0.0014 | | | | invalid, below | 3 h 32 min |
| **KELT-11 b** (pub. 0.0512; 4.93; 85.3) A (0.22.1) | not recorded (ADR 0031: 18 of 21) | no (2.63) | 0.0468 +- 0.0149 in | 6.27 +- 0.93 out | 65.2 +- 9.0 out | 47 | (6 min in ADR 0030) |
| A (0.24) | not recorded | no (1.85) | 0.0262 out | 7.65 out | 76.0 out | 72 | |
| D5 | **0.00** of 21 | **yes (0.40)** | 0.04633 +- 0.00018 out (by 0.2%) | 4.980 +- 0.087 out (by 0.0004) | **85.44 +- 0.53 in** | **5.5** | 44 min |
| D1 | 0.00 (forced) | b 0.98, a/R\* 2.30: not a fit of the planet | | | | invalid, below | 1 h 9 min |
| **WASP-127 b** (pub. 0.1004; 7.95; 88.2) A (0.22.1) | not recorded (ADR 0031: 6 of 30 in a later run) | no (1.65) | 0.053 +- 0.029 out | 9.57 +- 1.50 out | 80.1 +- 9.6 out | 205 | not recorded |
| D5 | **0.00** of 30 | **yes (0.17)** | 0.09925 +- 0.00021 out (by 0.7%) | 8.065 +- 0.062 **in** | 88.78 +- 0.42 out (by 0.08) | **7.1** | 42 min |
| **HD 3167 b** (pub. 0.0173; 4.48; 87.7) A (0.32.0) | 0.00 of 22 | yes (0.82), geometry wrong | 0.0201 out | 2.80 out | 73.0 out | 21.9 | |
| A (0.34.2, this week) | 0.00 of 22 | yes (0.16) | 0.01779 +- 0.00065 in | 4.62 +- 0.44 in | 88.06 +- 3.9 in | 2.3 | 18.5 min |
| A (0.34.2, second run, same settings) | 0.00 of 22 | yes (0.83), geometry wrong | 0.02026 +- 0.00068 out | 2.75 +- 0.52 out | 72.4 +- 4.2 out | 22.8 | 18.4 min |
| D5 | 0.00 of 22 | yes (0.22) | 0.01786 +- 0.00068 in | 4.71 +- 0.54 out (by 0.008) | 87.36 +- 4.3 in | 2.9 | 16 min |
| **WASP-39 b** (pub. 0.1457; 11.37; 87.77) A (0.22.1) | | yes | 0.14213 +- 0.00104 out | 11.50 +- 0.30 in | 87.86 +- 0.34 in | 8.0 | (0.8 h in ADR 0030) |
| A (0.24) | | yes | 0.14208 out | 11.45 in | 87.82 in | 5.8 | |
| D5 | 0.00 of 8 | yes | 0.14208 +- 0.00104 out | 11.48 +- 0.30 in | 87.85 +- 0.34 in | 7.3 | 38 min |

No fitted `norm` of any D5 arm is within 0.5% of a bound (the extremes, `norm` times f: 55 Cnc e 0.996 to 1.013, KELT-11 b 0.984 to 1.001, WASP-127 b 0.983 to 1.028, HD 3167 b 1.000, WASP-39 b 0.974 to 1.002).

**Against the pre-registered criteria**
1. **Met.** In D5 no curve of 55 Cnc e, KELT-11 b or WASP-127 b is more than 5% from 1 and each now fits a transit (b 0.75, 0.40, 0.17). This is the test the ADR could have failed, on the planet with the smallest tolerance (1.3%) and the next two. The only change was the bound.
2. **Met.** WASP-39 b D5 against both of its baselines moves by under 0.1 combined sigma in each of Rp/R\*, a/R\* and i; HD 3167 b D5 against this week's baseline by 0.1 to 0.2.
3. **Met for KELT-11 b (5.5 against 47 and 72), not met for 55 Cnc e (211 against 107).** For 55 Cnc e Rp/R\* and i moved towards the published values and a/R\* did not (the baseline's a/R\* was its prior, not a measurement, so the sum is a poor yardstick there, but the criterion as written failed and stays failed). For WASP-127 b, which the criterion did not name, 7.1 against 205.
4. **Not met for 55 Cnc e (59 min against 22) and KELT-11 b (44 min of first-stage sampling against a whole 6-minute baseline run of ADR 0030, whose own first stage was not recorded here); met for HD 3167 b (16 against 18.5) and WASP-39 b (38 against about 48 in ADR 0030); not read for WASP-127 b.** A fit that finds the transit takes longer than one that sits on the plateau, so this is not a defect of the bound, but the criterion said twice and the runs say 2.7 times and about 7 times.
- **HD 3167 b is bimodal from run to run, and the bound does not touch it (corrected 2026-12-19, evening).** Of three unbounded runs, two landed at a/R\* 2.75 to 2.80, i 72.4 to 73.0, Rp/R\* 0.0201 to 0.0203 (b 0.82 to 0.83: the 0.32.0 run and the second 0.34.2 run) and one at 4.62, 88.1, 0.0178 (b 0.16), which is inside every published range. The same code and settings gave both (two 0.34.2 runs), and every curve is at its level in all three, so this is not the plateau failure of this ADR. It is the a/R\*-inclination-impact-parameter degeneracy of a shallow transit (270 ppm), with two modes that the sampler finds by chance. The earlier version of this section read the first good run as a vanished failure; the second run showed otherwise. **The prediction that D5 would not rescue HD 3167 b is therefore consistent but untested**: its one D5 run landed in the good mode, which an unbounded run does one time in three, so it shows neither a rescue nor a failure. Runs that would tell: the inclination or a/R\* held by the stellar density (`a_prior_width=0.05`, two runs) and a second D5-type run, queued.
- **D1 arms are invalid (my design).** `normalise_limits` is one pair for the whole retrieval, set round the median flux of all curves. The sectors of 55 Cnc e sit between -1.28% and +0.43% of that median, of KELT-11 b between -0.13% and +1.61%, so 21% and 24% of the curves have a true level outside +-1%; the fits return a/R\* of 0.0014 and 2.30, and their "no wrong-level curve" is empty. D1 says nothing about a tighter bound. D5's global bound was within range for every planet (the largest sector offset is WASP-127 b's -2.7%).
- **What the evidence now is.** The mechanism of this ADR (the normalisation constant's wide prior against the flat-model plateau, a needle for precise photometry) predicted which planets fail and made a prediction that could fail on three planets; it held on all three. That is strong support, and it is still correlational on the saved runs plus these arms: no run was made that shows the plateau being left (the dynesty logs were not read). **What it does not settle:** 55 Cnc e's geometry; whether a smaller bound than 5% helps; what a per-curve bound does (curves divided by their median first); and the sampling time cost.

## Decisions
None yet. If the test passes: the bound enters the TESS-only path (and the multi-mission path, where the curves are divided by their median and the bound is [0.95, 1.05] or the tighter value found) as a default with an argument to change it; the version is bumped as a `feat:` or a `fix:` by what moves.

## Expected behaviour
A fit of a bright star no longer ends with a flat model and wrong-level curves; the console line of ADR 0034 does not fire for it. For a faint star, nothing changes.

## Verification
By the arms above, with the published medians (independent) and the baseline runs (regression). **Not covered:** a star whose level changes by more than the bound inside a window (a flare, a strong spot modulation): such a curve would hit the bound, which the check above reports.
