# 0016: Say when the batches of a folded fit disagree

- Status: Accepted (written after the work; see Acceptance test)
- Date: 2026-12-07

## Feature
TransitFit's folded stage fits the filters in batches (`max_batch_parameters`), each with its own copy of the
shared a/R\*, inclination, eccentricity and omega, and then combines them. In the all-missions fit of ADR 0014 the
two batches gave a/R\* 7.06 and 11.14 (about 8 sigma) and the reported joint value was the grazing one; nothing said
so. `check_fold` now compares the batches with each other.

## Scientific basis
- Batches that fit the same shared parameters to different filters of one target cannot both be right if they
  disagree by many times their errors; this is a consistency test, not a method from a paper, and **no paper was used**.
- How TransitFit 4.3.0 merges the batches in the folded stage was **not read from its source** (the comment at
  `retriever.py` line 1466 concerns the pre-fold step). Not needed for the check, which reads the batch tables.

## Acceptance test (written after the work, from the one real case)
The check must flag the two batches of the saved all-missions fit (a/R\* 7.06 and 11.14, i 80.9 and 87.1,
eccentricity 0.45 and 0.11) and must not flag batches that agree. **It was designed from that case, so it is a regression
check on it, not an independent test.** Run A of the same fit with eccentricity fixed (a/R\* 7.06 and 11.93) was a
second case it flagged during the run; run B (12.23 and 12.45, 0.6 sigma) is the first agreeing real case.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Read `plots/posteriors/folded/batch_<n>_samples_results_with_asymmetric_errors.csv` | They are the only per-batch results TransitFit leaves in the run folder | Rerunning each batch |
| Compare `a`, `inc`, `ecc` and `w` for every pair of batches; the gap is divided by the errors that **face each other** (the upper error of the lower value and the lower error of the higher one) | The posteriors are skewed (+4.3 and -0.03 on a/R\* in the failed fit) | The symmetric error |
| Flag above 3 sigma (the threshold of `check_fold`); fixed parameters (no error) are skipped | The same threshold as the other checks; **3 sigma was chosen, not calibrated** (roadmap 0.3) | A calibrated threshold (not yet measured) |
| Warn, write `batch_consistency.csv` to the run folder, and suggest a single batch or `fitting_mode='all'`; **never rerun** | A rerun costs hours and would hide the failure | An automatic rerun |
| **With `plot=False` TransitFit writes no batch tables, and the check says so** (it used to be silent) | A check that silently does nothing looks like a check that passed | Staying silent |

## Expected behaviour
A folded fit with several batches prints `The folded batches 0 and 1 disagree about 'a': ...` for each flagged
parameter and the advice, and writes `batch_consistency.csv` (all pairs, flagged or not). One batch, or a fit that
is not folded, prints nothing.

## Verification
`tests/test_fold_shifts.py`: the real batches of the failed fit (a 8.7, i 17, eccentricity 6 sigma; omega 1.6 sigma, not
flagged); the 3 sigma edge with facing errors; fixed parameters skipped; one batch or none; `check_fold` end to end on
the real run folder and on one without batch tables. Breaking the threshold, the facing errors, the ordering, the
call or the skip of fixed parameters failed a test. Run A and run B of ADR 0014 used it live: A printed the
disagreement, B printed none.
**Independent or regression:** regression on our own runs.

## What would make this wrong
Batches may legitimately differ when their filters carry different information (a/R\* from a noisy batch is broad,
so the gap is small in sigma, which is correct) or when the posteriors are multimodal in ways the Best value and
two errors do not describe. A false alarm rate is unknown: there are two agreeing and three disagreeing real cases.
