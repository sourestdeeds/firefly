# 0008: Asymmetric errors in the summary tables

- Status: Accepted
- Date: 2026-12-07

## Feature
The TESS summary tables (`firefly/data/spear.csv`, and `spear_ttv.csv` for TTV fits)
held only the symmetric error. TransitFit 4.3.0 also writes
`results_with_asymmetric_errors.csv` in folded mode, with a lower and an upper error.
For skewed posteriors they differ: WASP-39 b gave a period of 4.055282 with errors
-1.1e-6 and +2.5e-6, against a symmetric 1.1e-6.

## Scientific basis
No paper: the file comes from TransitFit's `new_error_analysis.py` (commit `6bb8ce9`,
described in `docs/transitfit-4-review.md`). The change that made the errors
asymmetric and the weighting of the samples was fixed upstream in pull request 9
(2026-11-27), read in that review.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Add ten columns at the end of the row: `<name>_lower` and `<name>_upper` for `pl_orbper`, `pl_tranmid`, `a_rs`, `pl_radj` (Rp/R*), `pl_orbincl` | Existing files keep their column order and readers by position keep working; a new file has the same order | Putting them next to the symmetric error, which would change the order of a fresh file but not an old one |
| The lower error keeps the sign it has in TransitFit's file (negative) | A copy of the file's convention | Flipping the sign |
| NaN when the file or a parameter is missing | Not written outside folded mode; not written for a fixed P | Failing the run, or writing 0 |
| `a_rs` for a/R*, which the table has no archive name for | `pl_orbsmax` is a/R* converted to AU | Reusing `pl_orbsmax` |

## Expected behaviour
**TESS-only runs only.** `MultiRetrieval` writes no summary row, so JWST and joint
fits are not affected. In TTV fits the period is fixed so its columns are NaN, and
the first epoch's value is used for t0, as for the symmetric error. Older rows have
no values for the new columns.

## Verification
Tests: a file in TransitFit's format is read; a missing file or parameter gives NaN
without stopping the others; `FitResults` picks up the file in its own folder. Run on
real output: WASP-39 b TESS (a/R* 11.54, -0.30 and +0.31, symmetric 0.31) and the
WASP-43 b TTV fit (period NaN, as expected). Parity ignores the new columns, and a test
checks they are present.
