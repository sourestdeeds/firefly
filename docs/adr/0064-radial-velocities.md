# 0064: Radial velocities beside the transit fit

- Status: **Proposed** (nothing of it is in the code; a prototype and its results are in [the research note](../radial-velocity-research.md))
- Date: 2026-12-22

## Feature
Fit the public radial velocities of the host before the transit fit, and use what they measure: the eccentricity and the argument of periastron (which decide what a/R\* and the inclination mean), the velocity amplitude K, and from K the planet's surface gravity, mass and density. Today a TESS-only fit always assumes a circular orbit (ADR 0039), and the other fits take `e` from the archive with priors half as wide as the value (ADR 0020).

## Scientific basis
Read from the raw PDF text on 2026-12-22 unless said otherwise; ids checked against the arXiv API. Details in the research note.

- **Dawson and Johnson 2012, arXiv:1203.5537**, Section 2, Eq. 3 to 7: a transit gives a/R\* times g, with g = (1 + e sin w)/sqrt(1 - e^2). A circular fit of an eccentric planet therefore returns g times the true a/R\*.
- **Bonomo et al. 2017, arXiv:1704.00373**, Section 3: velocities fitted with Gaussian priors on the period and the transit time from the transits, an offset and a jitter for each instrument, a trend where one is seen, velocities within the transit left out; `e` significant at 95% from 2.45 errors, and an eccentric model accepted at a Bayes factor above 20.
- **Arras et al. 2012, arXiv:1107.6005**, Eq. 16, 17, 23 and 24: the tide a planet raises on its star makes a signal at half the orbital period that looks like an eccentric orbit with w = 270 degrees and e K equal to the tidal amplitude, typically right to a factor of 2.
- **Gandolfi et al. 2017, arXiv:1706.02532**, Section 5.2: HD 3167 b's velocities gave e = 0.112 +- 0.024, which the authors did not accept (a chance of about 7% from a circular orbit). So 2.45 errors are not enough for a small planet.
- **Southworth, Wheatley and Sams 2007, arXiv:0704.1570**, Eq. 4: the planet's gravity from K, P, e, i and Rp/a, without the star's mass.
- **Householder and Weiss 2022, arXiv:2212.06966**: published values of w differ by 180 degrees between codes.
- **A sequential fit has published use here:** Bonomo et al. put the transit results into the velocity fit as priors. **No published support was found** for the direction used below (e and w from the velocities fixed in the transit fit), for the threshold in the tidal guard's angle, or for combining the three conditions of the rule. They are Firefly's own.

**Not read:** Kipping 2010 and 2014 on densities from transits, Pont et al. 2011 and Husnoo et al. 2012 on eccentricities, Rajpaul et al. 2015 on activity.

## The rule for a detected eccentricity (fixed before the scoring below)
The orbit is taken as eccentric when all three hold, and as circular otherwise:

1. `e` is at least 2.45 times its error (Lucy and Sweeney 1971, as quoted by Bonomo et al.);
2. the evidence for the eccentric model is higher by ln 20 = 3.0 or more (Bonomo et al.);
3. it does not look like a tide: not (w within 30 degrees of 270 **and** e K under twice the amplitude of Arras et al., Eq. 17).

## Acceptance test (written before the work)
**A. The velocity fit by itself, out of sample** (the prototype; one run each, no tuning). Twelve planets not looked at while the prototype was written: HD 17156 b, HD 80606 b, HD 189733 b, HD 209458 b, HD 149026 b, WASP-4 b, WASP-6 b, WASP-8 b, WASP-16 b, WASP-19 b, WASP-41 b, WASP-80 b. One planet and a linear trend for all. Velocities from HIRES (Butler et al. 2017) or the HARPS RVBank only. Compared with Table 8 of Bonomo et al. 2017 (their flag E or C, `e`, w, K). Much of the data is the same, so this tests the code and the rule and not the sky.
- A1. The rule gives Bonomo's flag for at least 11 of the 12, and calls no planet eccentric that they call circular.
- A2. For each planet both call eccentric, `e` and w agree within 3 combined errors.
- A3. K agrees within 3 combined errors for at least 11 of the 12.

**B. In the transit fit** (to be run by the queue when stage 2 is built; none has been run). TESS fits of three eccentric planets and three controls, each with and without the velocities, otherwise with the defaults. Eccentric: HAT-P-2 b (g 1.09), HD 17156 b (g 2.1), WASP-8 b (g 0.73); a planet without TESS data is replaced by the next of HD 118203 b and HD 80606 b before any fit is looked at. Controls: WASP-43 b, WASP-18 b, HD 3167 b.
- B1. For each eccentric planet a/R\* with the velocities is within 3 combined errors of the archive's default eccentric solution, and without them it is farther.
- B2. Rp/R\* moves by less than 1 of its errors in every one of the six.
- B3. The three controls are called circular, and their priors are then identical to today's.
- B4. a/R\*'s error with the velocities is not smaller than what the scatter of `e` and w alone gives.
- **It is wrong if** a control becomes eccentric, or if a/R\* of an eccentric planet moves away from the published value.

**C. No harm.** With no velocities found, no network, or a failed velocity fit, the run is the same as today's to the last digit (`dry_run.py` and `post_process_compare.py`), with one line that says so.

## Result of test A (2026-12-22, one run each, `score_a.py` of the prototype)
- **A1: not met.** WASP-19 b (Bonomo: circular) is called eccentric: e = 0.031 +- 0.007, 4.6 errors, ln evidence 5.4. Nine of the twelve flags agree; WASP-6 b and WASP-41 b, which we call circular, have the flag U (undetermined), which the criterion did not foresee and which counts against it as written.
- **A2: met** (HD 17156 b, HD 80606 b, WASP-8 b; at most 1.4 combined errors).
- **A3: met** (12 of 12, at most 1.9 combined errors).
- Four planets (WASP-16 b, 19 b, 41 b, 80 b) were run after a filler value of 1e8 m/s in the RVBank had crashed the first attempt; removing fillers is the only change, the rule was not touched.

**So the rule above is not good enough to be switched on.** WASP-19 b's false signal is in e cos w and leaves g at 1.001 +- 0.010, so a/R\* would not have moved; a condition on g, or the time of the secondary eclipse as a prior (Bonomo et al.), may be the remedy. Neither is tested, and testing them needs planets other than these twelve. A better rule is a condition for stage 2.

## Decisions
1. **Velocities first, then the transit fit (route a).** The transit times enter the velocity fit as Gaussian priors; `e` and w enter the transit fit.
2. **`e` and w are fixed in the transit fit at the velocities' medians, not given Gaussian priors**, and their uncertainty is added to a/R\* and the inclination afterwards from the velocity posterior through g. Why: TransitFit combines its batches by an inverse-variance average (`_utils.weighted_avg_and_std`), so a prior applied in every batch is counted once per batch (five batches turn 0.003 into 0.0013); it has no correlated priors; and it returns the absolute value of `e` and w. For HAT-P-2 b's posterior the rescaled a/R\* agreed with refitting to 0.004 in 9.0.
3. **Rejected for now: a joint likelihood in the fork (route c).** It must add K, offsets and jitters to every batch and count the velocities in every batch, for no gain where the transit says nothing about `e` by itself. It becomes worth it with a stellar density in the likelihood, or for the Rossiter-McLaughlin effect.
4. **Rejected as the main route: reweighting afterwards (route b).** A circular fit corrected by g is right to 0.4% (HAT-P-2 b) and 1.1% (e = 0.51 at periastron), and is kept as the check of route a. It fails where the circular fit is held by its own prior on a/R\*: 20% wide, against g of 2.1 for HD 17156 b.
5. **Velocities within the transit are left out** (Bonomo et al.). Kept, they moved HAT-P-2 b's g by 3 errors.
6. **One planet and a trend by default; other planets of the system from the archive.** No Gaussian process. A star whose velocities need more is reported as not usable, not fitted badly.
7. **`e` from one instrument with under 30 velocities is not used.** The 25 SOPHIE velocities of HAT-P-2 b by themselves gave `e` 5 errors from the HIRES value. (Our own number, chosen on that one case.)
8. **Off by default until test B is read.**

## Stages
| Stage | What | Needs |
|---|---|---|
| 0 | **No velocities at all:** a TESS-only fit fixes `e` and w at the archive's values when they pass conditions 1 and 3 above and w is stated, in place of a circle. Changes ADR 0039, so it needs its own ADR and test B's planets | nothing new |
| 1 | `velocities('<planet>')`: finds, cleans and caches the public velocities, fits them, prints K, `e`, w, gravity, mass. Stands alone, touches no fit | sources of the research note, Section 4; `dynesty` (there already) |
| 2 | `firefly(..., velocities=True)`: the result of stage 1 used as in decision 2; gravity, mass and density in the summary | a rule that passes A1 on new planets, then test B |
| 3 | The default, if B is met | the owner |
| later | several planets and activity; a joint likelihood with the star's density | a case that needs it |

## Expected behaviour
A run with `velocities=True` prints one line with the number of velocities, the instruments and the reference, one with K, `e` and w and whether the orbit is taken as eccentric or circular and by which condition, and the gravity among the results. The reference of each velocity set is in the output to be cited. Nothing found, or a failed velocity fit, prints one line and the fit goes on as today.

## Verification
The prototype's checks (Kepler's equation, batman's convention for w, the marginal likelihood against brute force, 24 injected orbits) and test A's result are in the research note. Test B and C: not run.

## What would make this wrong
- A published velocity set with times in another system, or in-transit velocities not recognised as such: 69 s moved WASP-18 b's e cos w by 4 errors.
- An outer planet or activity taken for eccentricity (HD 3167 b). Condition 2 is meant for it. **It happened in test A (WASP-19 b).**
- Filler values and repeated observations in the public files: one filler crashed the sampler with a segmentation fault that no `except` catches, so the velocity fit must run in a process of its own.
