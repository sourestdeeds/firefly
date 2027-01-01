# 0091: A faster check for a model without a transit

- Status: Accepted
- Date: 2027-01-01

## Feature
Each likelihood of TransitFit asks, for each lightcurve, whether the model has no transit, with `np.isclose(model_flux, 1, atol=0, rtol=1e-7).all()`. In a profile of a small fit of WASP-43 b (one process) it took 13% of the run, and timed by itself
it costs about 8 us, which is as much as the transit model of a lightcurve of a few hundred points. A plain comparison answers the same in about 2 us.

## Scientific basis
None: no number or method changes. The same line is proposed to SPEARNET in their pull request 12 (open), and it is copied from there, so that the two do not differ.

## Acceptance test (written before the work)
1. **The same answer:** the old and new expressions agree on flat, shallow, deep, boundary and non-finite models; and a seeded fit gives the same posterior samples and values, to the last digit, before and after.
2. **Faster:** the time of one likelihood of a real fit, taken without a profiler, is lower.
3. The tests of the fork and of Firefly's copy pass.

## Decisions
- **One line in the fork** (`_likelihood.py`), and the copy in `firefly/transitfit` made again by the script. Firefly could not do this from its side without replacing the whole likelihood function.
- The rest of SPEARNET's pull request 12 is not taken here (the owner wants TransitFit changed as little as possible).

## Expected behaviour
The same results, somewhat sooner.

## Verification
As above. The saving depends on the number of points and curves; one planet is timed.

## Results (2027-01-01)
1. **The same answer: met by a direct comparison, not by the one written.** In one fit of WASP-43 b, each of 416,785 likelihoods was also computed by 0.75.0's code, and all were identical. The posterior of a seeded fit "to the last digit" was a poor test: two seeded
   runs of 0.75.0 itself differ, as the sampler is not seeded, and so that part is **not met as written**.
2. **Met.** One likelihood took 169 and 178 us, against 219 and 240 us with 0.75.0 (two runs of each, alternating, while other fits ran).
3. **Met.** The fork's 31 tests pass, and the new one fails when the tolerance is changed; Firefly's quick tests run on Linux with the pull request.

## What would make this wrong
A model value for which the two expressions differ. `isclose` with these tolerances is `abs(a - 1) <= 1e-7`, and both are false for NaN and infinity; criterion 1 checks it.
