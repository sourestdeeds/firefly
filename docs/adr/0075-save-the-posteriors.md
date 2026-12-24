# 0075: Keep the posterior samples, and the corner plots of the batches only when asked for

- Status: Accepted (0.63.0; written before the code). Criterion 6 is not met on the planet it was tried on
- Date: 2026-12-24

## Feature
The owner asked for an argument that saves the posterior and the corner plots TransitFit makes. The samples were deleted at the end of every run "only for size", so a user cannot plot, combine or reweight a posterior without fitting again.

**What there is today.** TransitFit leaves the samples of every stage as pickles in `quicksaves/`, which `clean=True` deletes; `posterior.csv` keeps medians and errors. Its corner plots are always in the zip: one for the final fit (0.27 MB for HAT-P-36 b) and one for each batch (about 9 MB each: 93 MB of a zip of 131).

## Scientific basis
None is needed: nothing is computed that TransitFit has not computed. The samples of nested sampling carry weights; `analysis/posterior.py` (ADR 0065) reads them already.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The samples of the **final fit** are always kept, as `output_parameters/samples/final_batch_<n>.csv.gz` | About 0.3 MB, and size was the only reason to delete them | Keeping them only on request |
| `clean=False` keeps the samples and the corner plots of **every batch** too; the default, `clean=True`, does not | The batches are what is large, and they are working files, which is what `clean` is about. **The owner's idea, 2026-12-24**, on the first version | A new argument, `save_posteriors`, as this ADR first had it |
| With `clean=True` the corner plots of the batches are left out of the zip. The table beside each is kept | Over two thirds of a zip. The batch check reads the table | Leaving them in, as today |
| In a fit of one stage (`fitting_mode='all'`, `'batched'`) the batches are the final fit, and their plots and samples are always kept | There is no other result | |
| Compressed csv, one column for each parameter (`rp_f0`, `t0`, ...), with `weight` and `loglike` first | Opens anywhere, pandas reads it as it is | The pickles, which need TransitFit and dynesty of the same version |
| Samples under a millionth of the largest weight are left out | They are most of the file and none of the posterior: together under 1e-6 times their number of the largest weight | |
| The samples are as fitted. For a planet whose result is converted to an eccentric orbit (ADR 0066) they are those of the circular orbit, as the corner plot is; `orbit.json` has the factor | One file, one meaning | Converted samples, which would not match the plot |
| `clean=False` also keeps TransitFit's pickles and, unless TESS is alone, the run folder, as before | | |

## Acceptance test (written before the code)
1. The weighted median and the 16th and 84th percentiles made from the saved file of the final fit equal those of `posterior.csv` within 1e-3 of the error, for a circular fit of real data.
2. With `clean=True`, a run leaves what it left before except the corner plots of the batches (gone) and the samples of the final fit (new): the numbers, the verdict and the batch check are the same.
3. With `clean=False`, the corner plots of all batches are there, and one samples file for each.
4. A failure to save never stops a run or changes a value: it is one line.
5. Mutations are caught.
6. One real fit each way; the sizes of the zips are reported. The zip with `clean=True` is under half of what it was for a planet with several batches.

## Results (2026-12-24)
1. **Met** on two real fits of WASP-43 b (12 curves, 3 batches, `nlive` 100): a/R\*, i and Rp/R\* from the saved samples are within 0.0003 errors of `posterior.csv`, and so are the errors.
2. and 3. **Met** by the tests and by those fits, one with `clean=True` and one with `clean=False`.
4. and 5. **Met:** 16 mutations, all caught, two of them after a test was added or a needless line removed.
6. **Not met as written:** 18.8 MB, where the same zip with the corner plots of its three batches would have 34.2 (55%, and under half was asked). The share grows with the number of batches: of HAT-P-36 b's 131 MB, with eleven, the plots are 93. With `clean=False` the zip has 105.9 MB, 71 of them TransitFit's pickled priors, which Firefly does not use.

## Expected behaviour
No new line in the console for a run that works. The files and what `clean` does are in the reference.

## Verification
Regression checks and one real fit; no published number is involved.

## What would make this wrong
- Someone relies on the batch corner plots with `clean=True`. The release notes and the page of output files say where they went.
