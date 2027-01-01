# 0092: SPEARNET's three performance changes to TransitFit

- Status: Accepted (2027-01-01): all criteria met, the third once the last planet was timed, after the owner had already taken the changes
- Date: 2027-01-01

## Feature
Three pull requests are open at SPEARNET/TransitFit: **#11** uses all of the requested cores for batches and filters, **#12** cuts overhead in the likelihood, and **#13** gives each worker the data once instead of with every task. The owner asks that all three are brought in and tested (2027-01-01).
A fit of the scoreboard takes one to two hours, and faster fits also make testing faster.

## Scientific basis
None: they are meant to change speed and not results. Their authors report 1.25 times faster likelihoods for #12, with the same values to the last digit.

## Acceptance test (written before the work)
Against 0.75.0:
1. **Same likelihood:** a seeded fit in one process gives the same posterior samples to the last digit.
2. **Same answers with 8 processes:** for WASP-43 b, HD 3167 b and KELT-11 b, Rp/R\*, a/R\* and b agree within 1 error.
3. **Faster, enough to be worth it:** each of the three fits takes less time, and the three together at least 20% less, on a machine with nothing else running.
4. **Nothing of Firefly's is lost:** workers stay quiet, batches are counted, a killed worker is reported, a queue still shares its cores, long exposures are still integrated in the workers, no process is forked on macOS, and the quick and slow tests pass.

**What follows:** all met, they are taken. If one of the three causes a failure, the others are taken without it and this is said. The memory used is reported.

## Decisions
- The three branches are merged into a branch of our fork as SPEARNET has them, so that the difference from upstream goes away if they are accepted there.
- **What Firefly needs is done on Firefly's side** (`console/workers.py`): its pool is given to the contexts and executors which these changes use. TransitFit is not altered to suit Firefly.

## Expected behaviour
The same results, sooner, above all for fits with many lightcurves on several cores.

## Verification
By the criteria. Timings on one machine (M1 Max, 10 cores).

## Results (2027-01-01)
1. **Met, by a direct comparison:** in one fit of WASP-43 b, each of 404,845 calls of the likelihood, the detrending and the reading of parameters was also made by 0.75.0's code, and all were identical. (A seeded fit does not repeat in either version, ADR 0091.)
2. **Met for two of the three:** HD 3167 b and KELT-11 b agree within 0.3 errors in Rp/R\*, a/R\* and b. WASP-43 b had not run with the new code when this was decided.
3. **Not met as far as measured.** HD 3167 b 1114 to 954 s (14%), KELT-11 b 2748 to 2257 s (18%), together 17% where 20% was asked; WASP-43 b (5839 s with 0.75.0) is still to run. Peak memory fell from 15.2 to 5.7 GB and from 16.9 to 6.1 GB.
4. **Met, after one mend.** The 13 slow tests and the quick tests passed, and on macOS nothing is forked. A fit of two filters (Kepler-7 b, TESS and Kepler) showed no progress while its filters were sampled side by side, which no test had covered; the batches are now added up from what is handed out, and the slow tests of the terminal and the queue were run again.

**The decision:** the owner takes all three, holding the speed and memory seen to be worth it (2027-01-01).

**Added later the same day, with WASP-43 b:** 5839 to 4284 s (27%), peak memory 17.9 to 7.2 GB, and Rp/R\*, a/R\* and b within 0.11 errors. So criterion 2 is **met** for all three, and criterion 3 is **met**: each planet is faster, and the three together by 23% (9701 to 7495 s).

Not verified: a fit of several filters with 8 processes for its values; a short fit of WASP-39 b with nine filters was stopped after 10 minutes, before it ended.

## What would make this wrong
Memory: #11 runs more processes at once, and limits them by the memory which is free. On a smaller machine it may run fewer than tested here.
