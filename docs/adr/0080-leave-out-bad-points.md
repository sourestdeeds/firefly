# 0080: Leave out the bad points of JWST and CHEOPS curves

- Status: Accepted in part (2026-12-24, 0.70.0): the points are reported and many are a warning, **but none is left out unless `remove_outliers=True`**, since three tests did not show that it helps in general. TESS was tested at the owner's wish and is left as it is
- Date: 2026-12-24

## Feature
Before the fit, find the points of a JWST or CHEOPS curve that lie far from their neighbours, leave them out and say how many. Where they are many, warn that the curve is not to be trusted. `remove_outliers=False` turns it off. TESS, HST, Kepler, K2 and the user's own curves are not touched.

## Scientific basis
- **Vallisneri and van Haasteren 2017 (arXiv:1609.02144)**, read as `docs/literature.md` says: a few outliers raise the fitted noise and widen every error, as they do in our fits with `error_scaling`. They prefer a likelihood in which each point may be bad. That needs a change to TransitFit's likelihood and one more parameter for each filter; leaving points out is the simpler thing and is tried first.
- **Offringa et al. 2010 (arXiv:1002.1957)**: points are judged against a smooth estimate of the signal; a running median is among those they discuss, since peaks do not pull it.
- The first look that led here is in `docs/radio-astronomy-research.md`. **No paper read gives the numbers below**; they are ours.

## The rule
The distance of each point from the running median over 3 minutes, and at least 11 points. A point is bad if that is over 5 times the robust scatter (1.4826 x the median absolute distance) of the curve. Over 2% of bad points: a warning. The numbers were fixed after WASP-39 b's curves and KELT-11 b's CHEOPS visit had been seen, and before any other curve was looked at. A running median follows a slope without error, so an ingress is not cut.

## Acceptance test (written before the code)
The curves are those of the audits of ADR 0061 that hold a transit (some 340), less WASP-39 b's, which were seen. Depths are from a least-squares fit of the archive's shape with a quadratic baseline.
1. **Good points stay.** On white noise with a transit, at each curve's own times: at most 0.01% of the points are left out, and at most 0.01% of those in ingress and egress, also for a transit 2% deep at 100 ppm.
2. **Good curves do not change.** Of the curves with 2% of bad points or fewer, the depth moves by more than 1 of its errors in at most 5%.
3. **Bad points are found.** With 1% of the points of the curves that have none moved by 8 to 100 times the scatter, nine of ten downwards: at least 95% of them are left out, and the depth is within 1 error of the untouched one in at least 95% of the curves.
4. **Curves with many are better without them:** of those with over 2%, the depth comes nearer to the archive's in more curves than it goes away from it.
5. **In a fit** (one run each, off and on): KELT-11 b with CHEOPS, the error of Rp/R\* is no larger and Rp/R\* no further from the published 0.0512; WASP-39 b with PRISM, G140H and G235H, a/R\* and i move by under 1 combined error, and the check of ADR 0079 no longer names PRISM.
6. The dry run for TESS, HST, Kepler and own curves is as before; a failure is one line and the curve stays whole; mutations are caught.

**It is on by default if 1 to 3 and 6 are met.** If 4 fails, points are only left out of curves that have few and the others get the warning alone. 5 is reported, and a miss goes to the owner.

## First result, and what it changed (2026-12-24)
333 curves of 123 planets (`validation/outliers/audit_first_rule_2026-12-24.txt`).
1. **Met:** 0.005% of the points of white noise, 0.006% on the slopes.
2. **Not met:** 15 of 279 curves (5.4%) moved by over 1 error, where 5% was allowed. **The yardstick was poor:** most of the 15 were no good curves but had a few points so far off that the error of the depth falls by a factor of 2 to 10 without them. **But two of them show a real fault:** in WD 1856+534 b, whose transit lasts some 8 minutes, the rule cut the transit itself.
3. **Met:** 99.6% found, and the depth is back in all 69.
4. **Met:** nearer to the archive in 25 of 40 curves, further in 15.

**The rule as amended, before it was run again:** the running median is over 3 minutes and at least 11 points as before, **but never over a quarter of the transit's duration; where that leaves fewer than 5 points nothing is looked for.** The owner also asked for TESS to be tested. Its 11 points span 22 minutes, so the same limit matters there.

**Second test, written before it was run**
- A. Criteria 1, 3 and 4 again with the amended rule, and the two curves of WD 1856+534 b move by under 1 error.
- B. In place of 2: of the curves whose error does not shrink by over 10% (so that no bad point had weight in them), at most 2% move by more than 1 error.
- C. Planets seen more than once in the same mode: the depths of the visits agree better in more of them than they agree worse.
- D. **TESS** (some 1,590 saved curves of 23 planets, as cut by Firefly): criteria 1 and 3, and B; no planet's mean depth moves by over 1 of its errors.
- E. **TESS is included only if it gains something:** the scatter of the depths between the transits of a planet, over their errors from all points, falls by over 2% in more planets than it rises by as much, and in at least 3. If not it stays as it is, since a step that does nothing is not worth its risk.

The JWST curves are the same ones, so A and B are not independent of the change; C and the TESS curves are new.

## Second result (2026-12-24)
`validation/outliers/jwst_second_rule_2026-12-24.txt` and `tess_2026-12-24.txt`.
- **A: not met by a hair.** 1, 3 and 4 are met (0.002% of white noise; 99.1% found, back in 98.4%; nearer in 27 of 44). One of WD 1856+534 b's curves still moves by 1.003 errors: 5 points of 24 s are too few to follow so short a transit.
- **B: met.** 2 of 221 (0.9%).
- **C: not met.** Of the planets seen more than once in the same mode the visits agree better by over 2% in 15, worse in 22 and the same in 11. The large gains are where points were far off (Kepler-12 b's spread falls from 1.55 to 0.10 errors, TOI-3757 b's from 1.30 to 0.02, L 168-9 b's from 2.4 to 1.3); many of the losses are in G395H, where 3 to 20 points just beyond the limit go and the visits agreed to well within their errors before and after. TOI-4010 b's PRISM curves, with a tenth of bad points, agree worse (3.3 to 4.9).
- **D: met but for one part.** 1,576 curves of 22 planets: 0.007% of white noise, but 0.4% at 100 ppm and a depth of 2%; 99.1% found; no curve and no planet's mean depth moves by an error.
- **E: not met, so TESS is left as it is.** 201 of 534,324 points are bad. One planet's transits agree better by over 2% (GJ 436 b, 3.6%), none worse, and 3 were asked.

**A third and last step, written before it was run.** Points just beyond 5 scatters do no harm and cutting them gains nothing, so the limit is raised. The planets of the audits are sorted by name and dealt into two halves. Of 5, 8, 12, 20 and 30 scatters the one is taken that is best in the first half, where a planet's visits count by ln((1 + b^2)/(1 + a^2)), a and b their spread in errors before and after, so that changes well within the errors count for little. The fewest points of the running median become 7. **It passes if the sum over the second half is below zero, and B holds in it.** If it does not, no point is left out by default, and only the warning about curves with many is on.

## Third result (2026-12-24): not met
`validation/outliers/limit_edges_2026-12-24.txt`. In the first half 8 scatters is the best limit (-2.51). **In the second half it gives +1.58, where below zero was asked**; every other limit fails there as well (+0.58 to +1.89). B holds (2 of 129). The sum is largely that of TOI-4010 b, whose two PRISM curves have a tenth of bad points and disagree more without them; in the first half it is largely that of Kepler-12 b and TOI-3757 b, which agree far better.

So as the last step says, no point is left out by default. The limit of 8 is kept for the report, the warning and the option. With it (`jwst_final_2026-12-24.txt`) 245 of the 333 curves have at least one such point and 19 have over 2%, 17 of them PRISM's; no point of white noise is found; and of points put in at 8 to 100 scatters 96.6% are. (After the first two results a bad first or last point was found to be compared with itself. The two halves were run before and after that was mended, with the same outcome.)

**Criterion 5, the first pair (2026-12-25): KELT-11 b with CHEOPS, not met.** Five points of 1,512 are left out. The error of Rp/R\* falls from about 0.0010 to 0.0002, but the value goes from 0.0461 to 0.0457, further from the published 0.0512; a/R\* goes from 5.15 +0.22 -0.45 to 5.38 +0.03 -0.11, 3.8 sigma from the archive's 4.98. The verdict turns from `no inconsistency found` to `questionable solution`, since the scatter in 10 minute bins is 2.5 times that of random noise (the larger noise term of the first fit had probably hidden it). So the smaller errors are not to be believed as they stand. **The second pair (2026-12-25): WASP-39 b with NIRSPEC, met.** a/R\* moves by 0.0001 (0.005 combined errors) and i by 0.003 degrees (0.12). Without the option PRISM's Rp/R\* is 0.1294, 11.5% and 9.9 scale heights below that of G235H, and the check of ADR 0079 names it; with it, 5,004 of PRISM's points left out, it is 0.1510, 3.2% and 2.8 scale heights above, and it is not named. **The runs themselves did not say so:** their table of the NASA archive had been saved by a version before 0.69 and lacked the mass's error, so the check was silent, and these two lines are from the check's own code on the fitted values with a new table (mended in 0.71.1). PRISM is not right either way: 0.1510 is still 18 errors from the others, as a curve with so many bad points (23%) is not mended by leaving them out. Neither pair decides anything about the default, which stays off.

**What was learned:** a few points far off can spoil a depth, and leaving them out then mends it; a curve with a tenth of bad points is not mended by it. What decides between them was not found.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Left out, not given larger errors | TransitFit fits one noise term for each curve | A mixture likelihood, for now |
| Before the cut into epochs is normalised, on each split curve | The check of the transit, the ephemeris from the data and the fit then all see the same points | Leaving them out in the fit alone |
| JWST and CHEOPS only | TESS was tested (D and E above) and gained nothing | Every mission |
| The points are written to `bad_points.csv` | So that the user can see what was left out | |

## What would make this wrong
- A real, short event: a flare, or the planet crossing a small spot. Over 3 minutes and above 5 sigma it is cut, and nothing is lost for the depth, but it is no longer to be seen in the plot.
- Curves with an exposure of over 3 minutes: 11 points then span most of an ingress.
