# 0065: Report the middle of the posterior, not its highest-likelihood sample

- Status: **Accepted** (all criteria met, 2026-12-23; the acceptance test below was written before the code and the runs)
- Date: 2026-12-22

## Feature
The values a run reports for Rp/R\*, a/R\*, the inclination and b become the **median of the posterior with its 16th and 84th percentiles**, in place of TransitFit's `Best`. The owner asked for it on 2026-12-22, after ADR 0063.

`Best` is the sample of highest likelihood (`output_handler.py`, `Results`). It leaves the prior out, and where the light curves hardly tell the solutions apart chance decides which sample it is: HD 3167 b was reported at a/R\* 2.51 to 4.80 by six runs whose posteriors are the same, 4.2 to 4.4 with an error of about 0.5 (ADR 0063; published 4.48).

## Scientific basis
- The median with the 16th and 84th percentiles is what the marginalised prototype of ADR 0042 reports. **No paper was read for this ADR**, and none is claimed to settle which summary of a posterior is best; that nested samples must be weighted is how dynesty defines them (`logwt`), and TransitFit's own asymmetric errors are weighted in the same way.
- **TransitFit's own `median`, `per_16` and `per_84` are not used:** they are `np.median` and `np.percentile` of all samples, without the weights (ADR 0063).

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The samples are read from the pickles TransitFit leaves in `output_parameters/quicksaves/`, before Firefly deletes them | They hold every sample with its weight. TransitFit is not patched and the fit is not touched | A change to the fork, or a patch in the workers |
| **Only what is reported changes.** The fitted curves, the detrending, the fold and the plots of the light curve stay with `Best` | Along a curved valley the medians of a/R\* and i, each by itself, need not be a transit that fits the curves: they are a summary and not a model. `Best` is a model | Setting `Results.best` to the median, which would also detrend with it |
| b is computed for every sample and its own median reported | b of the two medians is not the median of b | |
| Several batches in the last stage are combined as TransitFit combines them, by an inverse-variance average, with medians in place of `Best` and each side's error by itself | The same rule as today, so that nothing else changes. It counts a prior once for each batch (ADR 0064), which this ADR does not repair | Pooling the samples of all batches, which is a mixture and too wide |
| P, t0 and the limb darkening stay as they are | P and t0 are combined with their correlation by the fork (ADR 0022), and none of them was seen to go wrong | |
| TransitFit's files are left as they are. The new numbers are in `output_parameters/posterior.csv`, with `Best` and the share of the posterior below it beside them | Tools and older runs read TransitFit's files | Overwriting them |
| If the samples cannot be read, the run reports `Best` as before and says so | Nothing after the sampler may lose a fit | |
| Under 100 effective samples (1 / sum of the squared weights) in any batch, the medians are not made and the run reports `Best` | Added while building it, before any acceptance run: 16 of the 96 saved pickles are smoke fits that `maxiter` ended with all the weight on one sample, and their percentiles would be a false, tiny error. 100 is Firefly's own number; finished fits have thousands | Reporting them |
| The verdict keeps reading `Best` | Its thresholds were chosen on `Best` (ADR 0049). A change of those needs its own test | |

## Acceptance test (written before the code and the runs)
1. **It is the posterior.** On nested samples (dynesty, `nlive` 500) of a two-dimensional Gaussian, and of a valley shaped like HD 3167 b's (flat likelihood along it, a Gaussian prior across), the median and the percentiles are within 0.1 posterior errors of the exact ones, for each of 10 seeds; and the values without the weights are not.
2. **HD 3167 b, two new runs with every transit** (one after the other, the settings of `hd3167_1222`): a/R\* within 4.05 to 4.55 in both, and within 0.25 of each other; Rp/R\* in the published range, 0.0169 to 0.0183, in both.
3. **No harm.** One new run each of WASP-39 b, WASP-43 b and WASP-4 b (capped at 32 curves, `seed` 1): the median of Rp/R\*, a/R\* and i is within 1 error of `Best`, and is not farther from the published value than `Best` by more than 0.5 of the error.
4. **Every saved run that still has its samples** (96 pickles from before `clean`): the file is written for each last stage, and where one batch was fitted the interval from the new code agrees with TransitFit's asymmetric errors where they can be compared. How far `Best` is from the median is reported, not judged.
5. **Nothing before the end changes:** the dry runs (`dry_run.py`) against the release before it are the same, and `post_process_compare.py` shows only the reported values and the new file.
6. Mutations (weights left out, b from the medians, batches pooled, percentiles swapped, `Best` reported) fail a test.

**It is wrong if** 2 fails, or a planet that is right today moves by more than its error.

**Not expected:** any help for 55 Cnc e or the simulated PLATO planet 0, whose likelihood itself is highest at the wrong place (ADR 0063).

## Results (2026-12-23; runs in `~/DEV/firefly-runs/median_1222`, frozen 0.52.0, `nlive` 800)
1. **Met** (`validation/posterior/check.py`, 10 seeds). The largest distance from the exact quantiles is 0.08 of the posterior error for the Gaussian and 0.095 for the valley; without the weights 2.0 and 0.7. In the valley, whose exact median is 4.26, the median of the ten runs lies between 4.24 and 4.28 and `Best` between 3.73 and 4.55.
2. **Met, the second run by little.** Published 4.48:

| HD 3167 b | a/R\* | b | Rp/R\* | `Best` of a/R\* and the share of the posterior below it |
|---|---|---|---|---|
| run 1 | 4.32 +0.25 -0.55 | 0.31 | 0.01771 | 2.78, 1% |
| run 2 | 4.52 +0.26 -0.63 | 0.36 | 0.01748 | 4.80, 87% |

   The two are 0.20 apart (0.25 was the limit) where `Best` is 2.0 apart. 4.52 is near the end of the range asked for (4.55) and nearer to the published value than run 1.
3. **Met.** The medians of Rp/R\*, a/R\* and i are within 0.44 errors of `Best` in all nine cases. Against the register's values (WASP-39 b 11.37, 87.75, 0.1457; WASP-43 b 4.83, 82.03, 0.15764; WASP-4 b 5.451, 88.935, 0.1524) four are farther than `Best`, by 0.23 to 0.44 errors (WASP-39 b in all three, WASP-4 b in Rp/R\*; 0.5 was the limit), and five are nearer.
   One run each: this shows no harm and no gain for these planets.
4. **Met.** All 96 pickles are read. 16 are smoke fits that were stopped early and are refused; for the other 80 the ends of TransitFit's asymmetric errors are reproduced to 0.02 errors. `Best` is a median of 0.5 errors from the median and over 1 error from it in 14 to 20% of them, at most 1.9. Only one pickle was of a last stage, the others of a filter's first.
5. **Met.** The dry runs of WASP-43 b, WASP-4 b and TrES-2 b give TransitFit the same as 0.51.0. The end of a run without samples is identical to 0.51.0's; with them only the four values, the line that says what they are and the row of `spear.csv` differ.
6. **Met:** 14 mutations, all caught, after a test was added for two that were not at first.

**Seen on the way:** the columns of the Results block ran together for HAT-P-2 b (`0.068628 +0.000089 -0.000092`); fixed, with a test.

## Expected behaviour
The Results block says `median of the posterior, with its 16th and 84th percentiles` and shows unequal errors where they differ. For HD 3167 b a/R\* is about 4.3 +0.4 -0.5 in every run.

## Verification
The published values of HD 3167 b used in criterion 2 are those of `docs/reference-values.csv` and ADR 0051. ADR 0063's grid is an independent calculation of the same posterior, but with limb darkening, P and t0 held.

## What would make this wrong
A posterior that the prior shapes and not the data: its median is then close to the archive's value whatever the light curve says, and looks right. The pull of the posterior (ADR 0051) and the errors against the prior (`NARROW` in the verdict) are what shows it. **For HD 3167 b this is partly so**: the light curves alone allow b from 0 to 0.9.
