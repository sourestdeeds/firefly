# 0034: Say when curves came out of the first stage at the wrong flux level

- Status: **Accepted** (2026-12-16) for a warning only; the out-of-sample test below is pre-registered and not yet run
- Date: 2026-12-16

## Feature
After a fit, read each fitted, detrended curve (`fitted_lightcurves/t0_f<filter>_e<epoch>_detrended.csv`) and warn, naming the filter and the epochs, if the median
of its normalised flux is more than 5% from 1. Write every curve's median to `curve_levels.csv` in the run folder (so it reaches the zip). The check never
stops a run and changes no result.

Why: test C and test A (ADR 0031, "Finding during test A") found that every run which fitted no transit had many curves whose fitted normalisation was far from
the data's level (medians from 0.50 to 1.31), and no run with a transit had one. Nothing in the pipeline said so: the console showed a finished fit.
This is roadmap stage 3 (a fit that judges itself), at its smallest.

## Scientific basis
**None published; no paper was used.** A flux normalised by a fitted constant should sit at 1 by construction, so a median far from 1 means the constant is
wrong: this is arithmetic, not a method from a paper. The evidence is our own saved runs. The TransitFit paper (arXiv:2103.12139) fits a normalisation constant per curve;
nothing in it, or in `docs/literature.md`, checks the result.

## Acceptance test (written before the code)
**Measured first, on the saved runs, before any code was written (2026-12-16):** 48 runs with fitted curves and results (the 0.22.1 baseline, the 0.24 refit,
test C and test A; `/tmp` script, output summarised here): the check would warn in **12 of 12 runs whose fit has b above 1 + k (no transit)** and in **0 of 36
whose fit is a transit**. The largest deviation of any curve in a transit run is 0.08%; the smallest, over the non-transit runs, of the largest deviation is 38%.
The threshold of 5% therefore sits in an empty range of two orders of magnitude on each side. This is in-sample (the threshold was chosen after seeing the data).

**Out-of-sample, to be run when test A finishes:** the six planets of test A not yet run (TrES-2 b, Kepler-7 b, TrES-3 b, WASP-43 b, WASP-4 b, WASP-18 b). Prediction: the check
warns **if and only if** `compare.py` says the run is `NO TRANSIT`. The baselines of those six were all transits, so the prediction is no warning for any of them.
**Wrong if:** a transit run warns (a false alarm), or a non-transit run does not (a miss). Either is reported as it is.

**Unit tests (real data):** curves from the saved WASP-127 b and WASP-39 b runs (`tests/fixtures/curve_levels/`, every 10th row): the wrong curves warn with their epochs and medians,
the clean ones do not; the check on a folder with no curves returns nothing; a failure inside the check is printed and never raised.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Warn only | The cause of the failure is not known (ADR 0031), so no retry or stop is justified; the warning says the geometry and depth are not to be trusted | Stopping the run; an automatic retry (stage 4) |
| 5% from 1, on the median of each curve | The median ignores a transit (windows are mostly out of transit); observed gap 0.08% to 38% | A threshold on the scatter; a chi-squared test (it needs a model) |
| Every fit, every filter | The failure was found in TESS-only runs, and the files are the same in the multi-mission path | Folded multi-filter runs only (where `check_fold` lives) |
| Write `curve_levels.csv` | A reader of the zip can see the levels without rerunning | Printing only |

## Expected behaviour
A fit whose curves are all within 5% of 1 prints nothing. Otherwise: `Warning: Filter 'TESS': 6 of 30 curves have a median normalised flux more than 5% from 1 (epochs 1, 3, 13-14, 19, 28; medians 0.60 to 1.31): their normalisation did not converge, so the fitted geometry and depth are not to be trusted (ADR 0034).`
followed by a line saying the cause is not known and that one planet (WASP-127 b) was rescued by tighter priors (ADR 0026), with the argument names.

## Verification
- In-sample, independent of the code: the 48 runs above (a regression-style measurement on our own output, not independent data).
- Unit tests on real curves, with mutation checks.
- Out-of-sample: pre-registered above.

## What would make this wrong
A transit fit with a wrong-level curve (the check would warn, and the fit might be fine); a non-transit fit with no wrong-level curve (the check is silent about a failure with another
cause). Neither occurred in 48 runs, all from 14 planets and three code versions.
