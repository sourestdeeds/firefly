# 0096: Guided sampling: the sampler is told where the answer lies, and the answer is unchanged

- Status: **Not to be merged as designed** (2027-01-02): stopped before the deciding runs, since repeats on fixed problems showed that its errors cannot be relied on
- Date: 2027-01-02

## Feature
Nested sampling begins with the whole prior and narrows it to the posterior, and for a batch of 25 parameters most of a fit's time goes on that. An option, `guided_sampling=True`, first finds the peak of the posterior with an optimiser (1 to 10 s) and then moves the prior volume to where the peak is, with the
likelihood changed to match, so that their product, and so the posterior and the evidence, stay the same. The guess affects how long a run takes and not what it converges to.

## Scientific basis
- **Chen, Feroz and Hobson 2019 (1908.04655):** redefining prior and likelihood with their product fixed leaves the inference unchanged. Read: abstract, and a passage on cost.
- **Petrosyan and Handley 2022 (2212.01760):** the mixture used here (their eq. 13), its run time in terms of the information gained, and the warning that a poor proposal makes the problem harder. Read: Sections 2.2, 3.3 in part, and the conclusions.
- **No paper read uses this for transits.** The safeguards, the shape of the proposal and its shares are ours.

## What was seen before this was written (an exploration, one batch of each planet, 200 live points, one core)
| | Now | Guided | Importance sampling (the referee) |
|---|---|---|---|
| KELT-11 b, minutes, log evidence | 6.4, -3824.4 | 1.9, -3839.9 | -3840.3 |
| WASP-127 b | 6.1, -4823.3 | 1.4, -4841.3 | -4841.6 |
| 55 Cnc e | 2.4, -1349.5 | 1.5, -1358.1 | -1358.9 |
| HD 3167 b | 2.3, -1145.6 | 0.9, -1155.0 | -1155.2 |

- **The sampler as it is set now biases the evidence,** by 9 to 18 here. It makes 10 slices for each new point (TransitFit's default), where dynesty's own default is 3 more than the number of parameters, 28. The medians of these batches agree all the same.
- **One guided run was wrong:** 55 Cnc e, 3 errors from the ordinary run, when the optimiser had stopped on a lower peak. The run itself found points 13 higher in log likelihood than the guess, so this can be seen.

## Design
- The proposal is a mixture over TransitFit's unit cube, where the prior is flat: two Gaussians about the peak (1.3 and 3 times its width, shares 0.65 and 0.25), and the whole prior (0.10), so that no part of the prior is ever shut out. Parameters which the data hardly hold keep their flat prior, and the others follow them.
- **Safeguards.** If no peak with a transit is found, the ordinary sampler runs. If a run finds a likelihood higher than its guess by more than 3, the guess was on a lower peak: it is made again from the better point and the run repeated, once; if that happens again, the ordinary sampler runs. Each of these is said in the log.
- It takes the place of `NestedSampler` in TransitFit's module for the length of a fit, in every process, and gives back samples, weights and likelihoods of the original problem. TransitFit is not edited.

## Acceptance test (written before the code and the runs which decide it)
1. **Exact:** on a problem whose answer is known, evidence and posterior are right with a good guess, with a poor one, and with two peaks of which the guess found the lower.
2. **The same planets:** full fits with 8 processes of HD 3167 b, KELT-11 b, WASP-43 b, 55 Cnc e and WASP-127 b, guided and not: Rp/R\*, a/R\* and b within 1 error.
3. **Faster, enough to be worth it:** the five together take at least 40% less time, and none takes longer.
4. **Safe where the truth is known:** on 96 injected transits (48 of each set of ADR 0050 and 0086), guided against not with the same version: no more fits over 3 errors from the truth in Rp/R\*, a/R\* or b, and the share of Rp/R\* within 1 error no more than 5 points further from 68%.
5. With the option off, everything is as before; the quick and slow tests pass.

**What follows:** all met, the owner is asked whether it becomes the default. 1 to 3 and 5 met and 4 not: it stays an option which says so. 2 or 3 not met: it is not merged.

**Reported without a criterion:** how often each safeguard acted; the errors of both arms on the injections, which will be the first measurement of 0.80.0's.

## Results (2027-01-02)
1. **Met:** `tests/test_guided.py`, ten tests on problems with known answers.
2. to 4. **Not decided: the runs were stopped** after one fit (HD 3167 b guided, 391 s), for the reason below. No injection was fitted.
5. The quick tests pass (one page of the documentation was mended for them); the slow tests were not run.

**Why it was stopped.** The first batch of five fits was saved, so that every method had the same problem, and sampled by two long Markov chains each (1.6 million steps; the two agree to an R-hat of 1.002 or better). They take no shape for granted and are the reference here. 800 live points, one core, two runs of each:

| Width of the error of a/R\* over the chains' | Ordinary (now) | Guided | Minutes: ordinary, guided, one chain |
|---|---|---|---|
| WASP-43 b | 0.98, 0.96 | 0.98, 1.00 | 13, 3, 7 |
| KELT-11 b | 1.03, 1.03 | 0.95, 0.93 | 31, 5, 12 |
| WASP-127 b | 0.92, 0.96 | **0.77, 0.76** | 29, 5, 11 |
| HD 3167 b | 0.96, 1.01 | **1.38, 0.86** | 11, 6, 5 |
| 55 Cnc e | 0.85, 0.94 | **0.62, 1.04** | 11, 6, 4 |

- **The posterior is a long curved valley** in a/R\*, inclination and radius (from 25 starts for 55 Cnc e the optimiser stopped all along it, within 7 in log likelihood). A Gaussian does not cover its ends, which are then reached only through the 10% left to the prior, and are missed or given too much weight. Leaving the shape of the planet flat (as in the guided runs above) helped and did not cure it.
- **Importance sampling from the same Gaussians, the referee of the exploration above, has the same blind spot,** so its agreement with the guided runs there is worth less than it seemed.
- **The sampler as it is now is sound for the planet's values:** its errors are 0.85 to 1.03 of the chains', about 4% narrow in the middle, although its evidence is biased. It is not why the errors of Rp/R\* are too small (ADR 0050).
- **The chains were the fastest way to a right answer** on all of the shallow or precise planets. Whether they replace nested sampling is the owner's decision, and would have an ADR of its own.

## What would make this wrong
- A second peak which neither the optimiser nor the 10% of the prior finds. Criterion 4 is the test for it.
- The comparison in 2 is with a sampler which is itself biased, so that a small difference need not be the guided run's fault.
