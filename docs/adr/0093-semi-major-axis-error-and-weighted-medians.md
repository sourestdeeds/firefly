# 0093: The error of a/AU and weighted medians in TransitFit's full output

- Status: Accepted
- Date: 2027-01-01

## Feature
In TransitFit's `full_output.csv` the error given for a/AU is the median and not the error (an "error" of 0.0136 AU on 0.0136 AU in a run of WASP-43 b), and the medians and percentiles of that table ignore the weights of the nested samples.
The owner's pull request 16 to SPEARNET corrects both. The owner asks that it is included (2027-01-01).

## Scientific basis
None: nested samples carry weights, and a summary of them has to use them; the other part is an index which was wrong.

## Acceptance test (written before the work)
1. The fork's tests, with the new ones of the pull request, pass.
2. In a real fit, the relative error of a/AU in `full_output.csv` equals that of a/R\* there, to within 1%.
3. Nothing which Firefly reports changes: the changed lines write only to `full_output.csv`, whose `Best` and `Error` of a/R\*, inclination and Rp/R\* (the columns Firefly reads) are as before.

## Decisions
The commit of pull request 16 is taken as it is, into the fork's `master`, and `firefly/transitfit` is made from it. Firefly's own weighted medians (`posterior.csv`, ADR 0065) stay.

## Expected behaviour
`full_output.csv` is right. Nothing else changes.

## Verification
By the criteria.

## Results (2027-01-01)
1. **Met.** 35 tests pass.
2. **Not met as written, and the criterion was wrong:** the error of a/AU includes that of the star's radius, so its relative error is not that of a/R\* (2.7 times it here). In a small fit of WASP-43 b, `full_output.csv` gives 0.01404 +- 0.00076 AU, the same as `Complete_results.csv`, which was right before.
3. **Met** by reading the change: the lines changed write only to the a/AU error and the median and percentiles of `full_output.csv`. Firefly reads its `Best` and `Error` of a/R\*, inclination and Rp/R\*.

## What would make this wrong
A place where TransitFit uses these medians to compute something else. The search found none outside the table.
