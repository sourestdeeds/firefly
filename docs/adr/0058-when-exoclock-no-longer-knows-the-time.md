# 0058: NASA's ephemeris when ExoClock's can no longer say when the transit is

- Status: Accepted (criterion 2 decides it; criterion 1 could not judge)
- Date: 2026-12-22

## Feature
The priors on P and t0 start from ExoClock's ephemeris where it has the planet (ADR 0025). NASA's replaces it only when the two disagree by more than 3 of their inflated errors and the planet's own timed transits favour NASA. An ephemeris that has not been updated for years has a large error at the date of the data, so nothing disagrees with it, and
a shallow planet has no timed transits to say so. The stale ephemeris is then kept although NASA has a precise one.

**Found on HD 3167 b (2026-12-22, by the check of ADR 0054).** ExoClock's prediction at the TESS data has an inflated error of 104 minutes and is 59 minutes early. NASA's has an error of half a minute as stated and is 3 minutes from the fitted mid-time. Measured at ExoClock's time the transit has S/N 2.9; an hour later it has 17. Every fit of this planet so far started an hour from the transit, with a t0 prior 104 minutes wide.

**How common.** Of 762 planets in both tables, ExoClock's inflated error at the end of 2025 is over 10 minutes for 199; for 138 of them NASA's stated error is under half of it. With NASA's error inflated as well, as the rule has it, 26 planets without a TTV flag switch, and for 19 of them the two are more than 10 minutes apart.

## Scientific basis
The error of a linear ephemeris at epoch E is hypot(sigma_T0, E sigma_P); both archives state the two errors. The inflation of the stated errors (2.05 for ExoClock, 5.17 for NASA) was measured in ADR 0025 on 3,944 TESS transits. No new paper was read.

## The rule (fixed before it was scored)
Use NASA's ephemeris, whatever the timings say, when **at today's date ExoClock's inflated error is over 10 minutes and NASA's inflated error is under half of it**. Otherwise ADR 0025 holds unchanged. (Written first as "at the date of the data". Changed to today's before criterion 2 was scored: the curves are cut round the chosen ephemeris before their dates are known, and a transit hours away would be cut off.) The two numbers are chosen and not derived: under 10 minutes the prior is narrow against a transit's duration and finds it; a factor of two keeps a mere tie with ExoClock, which was the closer of the two on 85% of planets.

## Acceptance test (written before the rule was scored)
1. **On the 3,944 timed transits of ADR 0025** (without the TTV flag): on the planets where the rule switches, the mean distance per planet from the measured mid-times is smaller with NASA's; and over all planets the rule is not worse than ADR 0025's. With fewer than five planets switched this says little, and is reported so: the set was chosen with both ephemerides older than the data, which leaves out recently updated NASA entries.
2. **On planets where the two are far apart now.** The 20 deepest-transiting planets (depth over stellar noise from the archive's radii and TESS magnitude) without a TTV flag among those the rule switches with a gap over 10 minutes: one TESS sector each, and the S/N of the transit (ADR 0054) at the two predicted times. NASA's is higher for at least 80% of those where either reaches 7.1.
3. **HD 3167 b:** the S/N at the start of a run is over 7.1.
4. **Nothing else moves:** the dry run of WASP-43 b, WASP-4 b, TrES-2 b and WASP-39 b is unchanged.
5. Mutations of both numbers, both inflations and the direction fail a test.

A caution on 2 and 3: NASA's newer ephemerides may have been fitted to the same TESS sectors. For a prior on the time that is an advantage and not a circularity: what is asked is where the transit is.

## Results (2026-12-22)
1. **Says nothing:** none of the 318 planets is one that the rule switches, so it changes nothing there. The set was chosen with both ephemerides older than the data.
2. **Met** (`validation/exoclock/stale_check_2026-12-22.txt`): 16 of the 19 planets have a light curve and the values needed, not the 20 asked for. In one sector 8 of them show the transit at either time. NASA's S/N is higher for 7 (GJ 367 b 12.0 against 1.1, LTT 3780 b 8.1 against -1.8, HD 3167 b 18.6 against 2.9, TOI-561 b 10.4 against 6.1);
   for TOI-2443 b the two are equal to the digits printed. Among the 8 not seen, NASA's is never the lower. The number of planets is small.
3. **Met:** 18.6 with NASA's ephemeris (2.9 before); TESS has one sector of it.
4. See the pull request.
5. **Met:** 8 mutations, all caught.

**Written before the runs (2026-12-22): does the right start settle HD 3167 b?** Four runs of `firefly('HD 3167 b')` with nothing edited but `nlive=800` and `nprocs=8`. Without a bound it has landed in the good mode (a/R\* near 4.5, b under 0.3) once in three runs from the wrong start (ADR 0040).
Four of four in the good mode would support that the wrong start made the second mode; it would still happen by chance once in 81 at one in three. Two or more in the other mode (a/R\* near 2.75, b near 0.8) would say that the start is not the cause. Three of four is reported as undecided.

**The runs (2026-12-22, 0.47.0): the start is not the cause.** All four are in the other mode: a/R\* 2.82, 2.53, 3.16 and 2.51 (+- 0.4 to 0.6), b 0.83, 0.86, 0.74 and 0.87, Rp/R\* 0.0187 to 0.0209, from S/N 18 at the right time. The ephemeris is still the right one to use; it does not settle this planet.
The mode was right in the three fits with a bound on the levels (ADR 0040, 0047) and in two or three of the three with the star's prior (ADR 0051), all of which started from the wrong time.

## Decisions
- **`ephemeris_source='exoclock'` and `'nasa'` still mean what they say**; the rule is part of `'auto'`.
- **The run says so**, with both errors.
- **Rejected for now:** searching the curves for the transit around the predicted time. It would help where both archives are stale, needs its own false-alarm test, and is the next step if this is not enough.

## Expected behaviour
`Ephemeris from NASA: ExoClock's is uncertain by 148 min today, NASA's by 5 min (ADR 0058).`

## Verification
1 is a forward test on data neither ephemeris used; 2 and 3 are real data, not independent of NASA's values. **Not checked:** what it does to a fit. HD 3167 b's two solutions (ADR 0040) may come from the wrong start; that needs runs.

## What would make this wrong
A NASA entry that is precise and wrong. ADR 0025 found NASA's errors 5 times too small on average, which the rule allows for, and some entries worse than that.
