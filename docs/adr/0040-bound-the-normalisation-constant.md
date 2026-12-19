# 0040: Bound each curve's normalisation constant to the data's level

- Status: **Proposed** (2026-12-19): the mechanism is read from TransitFit's code and checked against the saved runs (in-sample); the test below is written before the runs that decide it have finished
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

A further source, skimmed by a subagent and partly checked (`docs/literature.md`): the Manchester thesis of Priyadarshi (2025), whose Chapter 4 reproduces the TransitFit paper. It explains why a normalisation constant is fitted next to a polynomial with no 0-th order term (their degeneracy, p. 116) and says that raising the dimensionality of the parameter space "leads to instability in the nested sampling routines and can lead to inaccurate results" (p. 118), which is the general form of the failure studied here (one constant per curve, and four curves a batch). It gives **no bounds** for the constant. The two statements are consistent with the mechanism above and do not test it.

## Acceptance test (written before the runs that decide it have finished)
Arms, each one TESS-only fit of the same planet, nlive 800, 8 processes, the 0.34.2 snapshot, the only change `normalise_limits = [(1 - t) / f, (1 + t) / f]` with f the median flux of the star's curves: **D5** t = 0.05, **D1** t = 0.01 (55 Cnc e and KELT-11 b only). Planets: 55 Cnc e and KELT-11 b (the two with tolerances under 2%), WASP-127 b (7%), HD 3167 b (9%), and WASP-39 b as a clean control. The baseline arm A is the existing runs (55 Cnc e: five fits across ADR 0031 and this week; HD 3167 b: one, with a second being repeated).
- **Right:** (1) in D5, no curve of 55 Cnc e, KELT-11 b or WASP-127 b is more than 5% from 1, and each of them fits a transit (b below 1 + k); (2) on WASP-39 b, and on HD 3167 b where the mechanism predicts nothing, Rp/R\*, a/R\* and i move by less than the larger of one combined sigma and the known scatter (ADR 0031, test C); (3) for 55 Cnc e and KELT-11 b the answer is closer to the published medians than the baseline's (`ps_all.csv`, in published spreads); (4) the sampling time is no more than twice the baseline's.
- **Wrong if:** a failing planet still has wrong-level curves with the bound (then the needle is not the mechanism, or not all of it); or a planet that fitted a transit moves away from the published values by more than the criterion; or the bound excludes the data's level (a curve whose fitted `norm` is at a bound: reported, with the planet, as a sign that the bound is too tight).
- **Prediction that could fail:** HD 3167 b, whose tolerance (9%) is above the others' and whose curves are all at level, is **not** rescued by D5. Its failure (a/R\* 2.8 against 4.5, i 73 against 87.7) has some other cause, to be studied separately (roadmap item 1).
- If D5 leaves 55 Cnc e failing and D1 does not, the number is chosen from D1 and the planets between; if both fail, this ADR is wrong about the mechanism and is withdrawn.

## Results so far (2026-12-19; read with `validation/scoreboard/norm_arms.py`; arms for the other planets still running, to be added here)
All arms: TESS-only, 0.34.2 snapshot, nlive 800, 8 processes, `normalise_limits` the only change. A is the unbounded baseline, D5 and D1 bound `norm` to +-5% and +-1% of 1/f with f the median flux of **all** the star's curves.

| 55 Cnc e (published: Rp/R\* 0.0187, range 0.0180 to 0.0202; a/R\* 3.52, 3.47 to 3.61; i 84.65, 83 to 90.4) | wrong-level curves | Rp/R\* | a/R\* | i | b | first-stage sampling |
|---|---|---|---|---|---|---|
| A (baseline, this week) | 0.72 of 122 | 0.0214 +- 0.0053 (outside) | 3.92 +- 0.66 (outside) | 55.0 +- 9.2 (outside) | 2.25: **no transit** | 22 min |
| D5 | **0.00** of 122 | **0.01956 +- 0.00019 (inside)** | 2.61 +- 0.10 (outside) | 73.3 +- 1.3 (outside) | 0.75: a transit | 59 min |
| D1 | 0.00 of 122, **but see below** | 0.027 +- 3.03 | 0.0014 +- 0.0018 | 72.9 +- 7.6 | 0.00 | 3 h 32 min |

Against the criteria written above, for 55 Cnc e:
- **Criterion 1 (no wrong-level curve, a transit is fitted): met by D5.** The failure the ADR describes (wrong levels, `b` above `1 + k`, a flat model) is gone, with nothing changed but the bound. This is the first test of the mechanism and it passed for the planet with the smallest tolerance (1.3%).
- **Criterion 3 (closer to the published medians than the baseline, summed in published spreads): NOT met by D5 as written.** The sum is 211 against the baseline's 107. The a/R\* term dominates (published spread 0.0044: 205 against 90), and the baseline's a/R\* was not a measurement (its error, 0.66, is its prior). Rp/R\* moved from 3.7 to 1.2 spreads and into the published range; i from 13.3 to 5.1 spreads, still outside. **The pre-registered criterion fails, and it stays recorded as failed.**
- **Criterion 4 (sampling no more than twice the baseline's): NOT met.** 59 minutes against 22 (D5) and 3.5 hours (D1). Part of the D5 time is two fits sharing the machine for 20 minutes; the D1 time is not.
- **What D5 leaves unexplained.** With a transit now fitted and a depth error of about 0.5%, the geometry is a/R\* 2.61 and i 73.3 (b = 0.75) against 3.52 and 84.65 in the literature. The data may prefer it, or the window (a whole orbit for this planet at 1.00, capped at +-0.15 phase by ADR 0037), the planet's variable thermal emission or the quadratic baseline may bias it; none of these was tested. That is a second problem, not the one this ADR set out to fix.
- **D1 is not a valid test of a tighter bound, by my design.** `normalise_limits` is one pair for the whole retrieval, and the bound was set round the median flux of all curves. The three sectors of 55 Cnc e sit at +0.40%, between -0.68% and +0.02%, and -1.28% from that median, so 21% of the curves (all of sector 23) have a true level **outside** the +-1% bound. The fit is then forced to a wrong level for those curves and returns a/R\* near zero. Its "no wrong-level curve" is empty (the bound forces it). A bound relative to each curve's own level needs the curves divided by their median first (the multi-mission path does that); D1 says nothing about whether +-1% would work there.

## Decisions
None yet. If the test passes: the bound enters the TESS-only path (and the multi-mission path, where the curves are divided by their median and the bound is [0.95, 1.05] or the tighter value found) as a default with an argument to change it; the version is bumped as a `feat:` or a `fix:` by what moves.

## Expected behaviour
A fit of a bright star no longer ends with a flat model and wrong-level curves; the console line of ADR 0034 does not fire for it. For a faint star, nothing changes.

## Verification
By the arms above, with the published medians (independent) and the baseline runs (regression). **Not covered:** a star whose level changes by more than the bound inside a window (a flare, a strong spot modulation): such a curve would hit the bound, which the check above reports.
