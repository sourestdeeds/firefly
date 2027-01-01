# 0092: SPEARNET's three performance changes to TransitFit

- Status: Proposed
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

## What would make this wrong
Memory: #11 runs more processes at once, and limits them by the memory which is free. On a smaller machine it may run fewer than tested here.
