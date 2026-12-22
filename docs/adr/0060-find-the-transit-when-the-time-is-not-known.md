# 0060: Look for the transit when the ephemeris does not know the time

- Status: Accepted (all criteria met)
- Date: 2026-12-22

## Feature
The light curves are cut round the predicted times and the prior on t0 is centred on them. ADR 0058 takes NASA's ephemeris when ExoClock's is stale and NASA's is good. When neither is good the prediction can be hours off: the transit is then outside the cut curves, or at their edge, and a shallow planet has no transit clear enough in one curve to be timed (ADR 0015). All its
transits together can be. Before the curves are cut, the uncut light curves are searched for the transit round the predicted time, with all epochs stacked, and the ephemeris is moved to where it is found.

## Scientific basis
- The measurement is that of ADR 0054 (Pont, Zucker & Queloz 2006, astro-ph/0608597: depth over its uncertainty with red noise), repeated at trial times. The period is taken as known.
- The threshold is S/N 7.1 (Sullivan et al. 2015, arXiv:1506.03845), set there for a search over far more trials than the few hundred here.
- **No published support** for the trigger and the range below; they are Firefly's own.
- No new paper was read. A box search over periods (Kovacs et al. 2002) is not what is needed and was not read.

## The rule (fixed before it was scored)
- **Only when needed:** the inflated error of the chosen ephemeris at the data (ADR 0058's `measured_error`) is over a quarter of the transit's duration. Otherwise nothing is searched.
- **Range:** three such errors either side, and never more than 0.45 of the period. Steps of a tenth of the duration, then a finer pass round the best.
- **At each trial time** every epoch's points within 1.5 durations are fitted with a straight baseline and the archive's transit shape, and the depths are averaged (ADR 0054).
- **Accepted** if the best S/N is at least 7.1, the depth is one that the prior on Rp/R\* can reach, and it is higher than at the predicted time by at least 3. The ephemeris's t0 is then moved by the offset. The width of the t0 prior becomes the larger of a tenth of the duration and five times the error of the offset; the period prior stays.
- **TESS alone**, whose light curves are all at hand before they are cut.

## Acceptance test (written before the code)
Offline, `validation/preflight/check_find.py`, on the injection store of ADR 0050 (eight stars, 40 star and sector pairs, one sector at a time).
1. **No transit there:** the search 0.3 of a period from the real transit, within 0.15 of a period either side (so that the real one is out of reach): accepted in at most 1 of the 40.
2. **Known transits:** the 96 injections, each predicted wrongly by a random offset within 0.15 of a period: of those with a true depth over 10 of its errors, at least 95% are found within a quarter of the duration.
3. **HD 3167 b** from ExoClock's ephemeris: moved by 59 minutes, within 10.
4. **Nothing moves that is known:** none of the 14 scoreboard planets is searched, and the dry run of WASP-43 b, WASP-4 b and TrES-2 b is unchanged.
5. Under 30 s for ten sectors.
6. Mutations of the trigger, range, threshold, gain and sign fail a test.

## Results (2026-12-22, `validation/preflight/check_find_2026-12-22.txt`)
1. **Met:** 0 of 40 accepted; the highest S/N is 4.6.
2. **Met:** 96.7% of the 90 with an S/N over 10 at the true time. The other three (6, 1 and 2 minutes from the truth to begin with) were not moved because nothing was to be gained. The first run of the script gave 92.2%: its range reached the star's own planet, which was found instead of the injected one in four cases. The range was then limited to the
   injected one, as criterion 1 does; the rule was not changed.
3. **Met:** moved by 56 minutes. In the run itself t0 becomes 2460220.5559; NASA's ephemeris, which was not used, says 2460220.5563.
4. See the pull request for the dry run. None of the 14 planets is searched: their errors at the data are at most 4 minutes and a quarter of their durations at least 15. How often it will be used: 2,930 of the 4,270 planets with an ephemeris, its errors and a duration have an error over a quarter of the duration today, most of them planets of Kepler with NASA's errors inflated by 5.17.
5. **Met:** 5.7 s for ten sectors.
6. **Met:** 15 mutations, all caught.

The error of the offset is too small by about a factor of two (the median miss is 2.3 of them), which the width of the prior, five of them, allows for.

## Decisions
- **Before the cut**, not after: a window of 0.15 of the period does not hold a transit that is further away.
- **The run says so**, with the offset and the S/N at both times.
- **Not used:** with `fit_ttv`, `edit_priors=True` or an ephemeris without errors.
- **Rejected:** always searching (a known time needs no search, and every search has a false alarm rate); fitting the period too (its error across one planet's TESS data is small against the duration except for the stalest entries, for which the search fails and says so).

## Expected behaviour
`The ephemeris is uncertain by 104 min at the data. The transit is 59 min later than predicted (S/N 17 there, 2.9 at the predicted time): t0 moved (ADR 0060).` If nothing is found: `... No transit was found within +-X h of the predicted time; the ephemeris is kept.`

## Verification
Real TESS noise with known answers; one real planet. **Not checked:** what it does to a fit, and stars much more active than these eight.

## What would make this wrong
Another planet of the same star, or an eclipse, in the range. The period is the planet's own, so only something that repeats with it would add up.
