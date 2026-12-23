# Validation

Scripts that measure something about the pipeline with real data, run by hand, with their dated
output kept beside them. They are not part of the test suite (some need the saved runs or hours of
compute) but `tests/test_validation.py` runs the cheap ones on the fixtures so they stay working.
Every result states whether it is independent data or a regression check, and what it can and cannot
show (`docs/roadmap.md`, Phase 0).

| Script | What it measures | Output |
|---|---|---|
| `estimator_montecarlo.py` | Detection, mid-time error calibration and the period check of the data ephemeris on synthetic curves (roadmap 0.5, tier A) | `estimator_montecarlo_2026-12-07.txt` |
| `overnight/run_overnight_queue.py`, `overnight/summarise.py` | The queue run on 2026-12-07 to 08 (one job at a time, a frozen snapshot of the code): an end-to-end run of the real `firefly()` on a terminal, repeats of runs B and C, the archive product count. The paths in them are the author's machine's | `overnight/summary_2026-12-08.md` |
| `timing_audit.py` | Each instrument's mid-times against a line fitted to the other instruments' (roadmap 1.2b) | `timing_audit_2026-12-07.txt` |
| `scoreboard/dry_run.py` | The inputs a fit would be given (priors, ephemeris lines, cut curves, fitting mode, with hashes), for the 14 scoreboard planets, **without fitting**; `--compare` says which planets two versions of the code give different inputs, so only those are refitted | `dry.json` per planet in the folder given |
| `scoreboard/test_c_2026-12-15.txt`, `.json`, `_PLAN.md` | Test C of ADR 0031: four planets, four runs each on main 0.28.3; the plan was written before the runs, the table is the sd over the reported error per parameter, and the offset from the consensus | the files themselves |
| `scoreboard/compare.py` | Two scoreboard folders side by side: value, error, distance from the target, how far it moved, how the error changed, and a WORSE flag for a move of more than 1 sigma away (the baseline of one run has no scatter, so the flag is a prompt to look) | a markdown table on stdout |
| `velocities/score.py`, `bonomo_2017_table8.csv`, `velocities/nasa_index.py` | ADR 0067: `velocities()` against the classification, `e`, w and K of Bonomo et al. 2017 for planets it was not made on; and how the index of NASA's velocity files is made | `velocities/score_2026-12-22.txt` |

## Results so far

**Run-to-run variance, first part (0.4, 2026-12-11; four runs each, `overnight/variance_2026-12-11.md`).**
WASP-39 b TESS: a/R\* and i scatter by about a fifth of their reported errors and agree with two published values
to 0.3 sigma; P scatters by 0.87 of its error (fails the criterion of 0.5). WASP-43 b HST: a/R\* and i scatter by
**as much as their reported errors** (so the real uncertainty from one run is about 1.4 times what is printed), P by
0.58, Rp/R\* by 0.35. Its a/R\* stays about 7 sigma below the published values, the discrepancy ADR 0011 already
records, so that is not sampler noise. Four runs make each ratio uncertain by about 40%.

**Cross-instrument timing (1.2b, 2026-12-07; the curves are our fixtures, the errors are those of
`fit_midtime`, whose calibration is not yet measured).** WASP-39 b: NIRISS +52 +- 48 s, NIRSpec G235H
+101 +- 55 s and TESS -59 +- 16 s from a line through the other instruments. HAT-P-26 b: NIRISS -169 +-
104 s and TESS +168 +- 80 s, the opposite sign, with single-transit errors of 100 to 140 s. **The sign is
not consistent across the two planets and the errors there are as large as the offsets, so these data do
not support a per-instrument offset parameter and do not rule one out**; they need more planets with
precise JWST and TESS times. The ground curves of HAT-P-26 b (-780 +- 223 s) are compared with a line
through only two instruments that disagree with each other, and mean nothing.

**HST times (1.2a, `tests/test_real_data.py`).** Iraclis's BJD_TDB equals an independent astropy conversion
of the MAST header times at mid-exposure, to 0.00 s over the 75 exposures of `iccz30` (from the geocentre;
the start of the exposure would be 51.6 s off).

**Estimator Monte Carlo (0.5 tier A, 2026-12-07; synthetic curves, 300 draws per cell; the acceptance criteria are in the
script header, written before the first run).** Detection: no transit is accepted in 0 of 300 draws at every noise level, a
signal to noise of 10 or more in 300 of 300 (criterion 1 met; SNR 5 is accepted in 31%). Period: the data period is within 3
combined sigma of the truth in 100% of draws for an archive period right or wrong by 1, 3 and 10 sigma, the disagreement
warning fires in 0% (right), 33% (3 sigma wrong) and 100% (10 sigma wrong), and a prior 5 times the data error holds the
truth in 100% (criterion 3 met). **Criterion 2 (the error on a mid-time) FAILS in three of nine cells, as measured and not
re-tuned:** with white noise and the true shape the rms of (fitted - true)/error is 0.89 to 1.00 (met), but with red noise at
sigma 4e-3 it is 2.44, and with the shape wrong by 20% in depth and a/R\* it is 1.93 at sigma 1.7e-3 and 2.52 at sigma 4e-3
(the limit was 1.6), and 'within one error' falls to 0.30 to 0.50. So **the error scaling by max(1, sqrt(chi2 red), beta)
under-covers the error of a mid-time when the noise is red or the shape is wrong**, by up to 2.5 times. The period checks
above still held in every cell tried, since the period comes from several curves fitted together and the clipping and the
5-times-wider prior leave room. What this does and does not show: a noise model we chose, not real curves; the estimator is
not wrong in its centre (the mean of the normalised error stays within 0.15 of zero in every cell, within the 0.2 allowed for
white noise and 0.5 for the harder cases), only in its stated size.
