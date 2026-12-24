# 0080: Leave out the bad points of JWST and CHEOPS curves

- Status: Proposed (the test is written before the code)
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

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Left out, not given larger errors | TransitFit fits one noise term for each curve | A mixture likelihood, for now |
| Before the cut into epochs is normalised, on each split curve | The check of the transit, the ephemeris from the data and the fit then all see the same points | Leaving them out in the fit alone |
| JWST and CHEOPS only | In TESS's curves at most 0.3% of the points are over 4 sigma and no depth moved | Every mission |
| The points are written to `bad_points.csv` | So that the user can see what was left out | |

## What would make this wrong
- A real, short event: a flare, or the planet crossing a small spot. Over 3 minutes and above 5 sigma it is cut, and nothing is lost for the depth, but it is no longer to be seen in the plot.
- Curves with an exposure of over 3 minutes: 11 points then span most of an ingress.
