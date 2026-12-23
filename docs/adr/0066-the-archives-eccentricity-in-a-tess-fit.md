# 0066: A TESS-only fit takes the archive's eccentricity when it is measured and matters

- Status: Accepted (0.59.0; the second version meets its test. The first, which held e in TransitFit, failed criterion 3; each acceptance test was written before its code and runs)
- Date: 2026-12-22

## Feature
A TESS-only fit takes every orbit as a circle unless `fit_eccentricity=True` (ADR 0039). For a planet on a really eccentric orbit this puts a/R\* off by the factor g = (1 + e sin w)/sqrt(1 - e²), and nothing in the light curve shows it (ADR 0064). This ADR **holds e and w at the archive's values** for the planets where they are measured, do not look like a tide, and matter. The owner said it is worth a try (2026-12-22). It changes decision 1 of ADR 0039 for those planets only.

## Scientific basis
For the rule nothing new was read; it uses what ADR 0064, 0039 and 0020 read, each with its row in `docs/literature.md`: g and what a circular fit returns (Dawson and Johnson 2012, arXiv:1203.5537, Eq. 3 to 7); 2.45 errors for a significant e (Bonomo et al. 2017, arXiv:1704.00373); a tide on the star looks like an orbit with w = 270 degrees (Arras et al. 2012, arXiv:1107.6005), and WASP-12 b's e is most likely that (Yee et al. 2020, arXiv:1911.09131).
**No published support** was found for the limit of 0.1 on a tide-like e, for the 3% below which e is left out, or for holding e and w fixed in a transit fit; they are Firefly's own.

## What the archive says (measured before the rule was chosen; NASA table of 2026-12-21, planets with a transit geometry)
275 planets have an e of at least 2.45 errors and a w. 13 of them look like a tide by the rule below, WASP-12 b among them. Of the other 262 a circle puts a/R\* off by over 3% for 198 and by over 20% for 88.

## The rule
e and w are held at the archive's values when all hold; otherwise the orbit is a circle, as today:

1. the archive is NASA's (the only one with a measured error), it gives e, its error and w, and e is not a limit;
2. e is at least 2.45 times its error;
3. it does not look like a tide: not (w within 30 degrees of 270 **and** e under 0.1);
4. it matters: g is at least 3% from 1.

| Decision | Why | Rejected |
|---|---|---|
| Fixed, not a Gaussian prior | A transit says nothing about e; TransitFit counts a prior once for each batch and returns the absolute value of w (ADR 0064) | The archive's error as the width; ADR 0039's R3 |
| Condition 3 by e alone | Arras' amplitude needs K, the masses and the radius, which are not all in the row. Tidal signals have e K of tens of m/s against a K of hundreds or more | Their Eq. 17 |
| Condition 4 | Under 3% a circle costs no more than the fit's own error, and small e are where false ones are (WASP-19 b, ADR 0064) | Taking every significant e |
| w is given as 0 to 360 degrees | TransitFit returns absolute values | |
| The run says what g is and what the errors of e and w add to a/R\*'s error | The fit's own error is conditional on them | Adding it to the reported error without saying so |
| `fit_eccentricity=False` still gives a circle, `True` still frees e | As they are documented | |

## Acceptance test (written before the code and the runs)
1. **Who changes.** Dry runs: the priors of WASP-12 b, WASP-121 b, WASP-19 b, WASP-4 b, WASP-18 b, 55 Cnc e, WASP-43 b, HD 3167 b, KELT-11 b, WASP-127 b, HAT-P-26 b, TrES-2 b and WASP-39 b are identical to the release before; those of HAT-P-2 b, HD 17156 b, HD 118203 b and K2-25 b have e and w fixed at the archive's.
2. **It gives back what was put in.** On noiseless transits of HAT-P-2 b's, HD 17156 b's and K2-25 b's orbits a fit with e and w held returns a/R\* within 0.5% and i within 0.1 degrees; with a circle a/R\* comes back g times too large.
3. **Real fits** of HAT-P-2 b, HD 118203 b and HD 17156 b (whichever of them have TESS transits, in that order the first two that do), each with the rule and with `fit_eccentricity=False`, on the same curves (at most 32, `seed` 1). For each planet a/R\* with the rule is within 3 combined errors of a published value whose own fit had the eccentricity in it, the value and its source written here before the runs are read, and nearer to it than the circle's; Rp/R\* differs between the two by less than its error.
   **The published values (added before any run was started):** HAT-P-2 b a/R\* 8.99 +0.39 -0.41 and Rp/R\* 0.07227 +- 0.00061 (Pál et al. 2010, arXiv:0908.1705, transits and velocities fitted together, e 0.517); HD 118203 b 7.24 +- 0.15 and 0.05538 +- 0.00023 (Pepper et al. 2020, arXiv:1911.05150, first column of its table: TESS, velocities and the star fitted together, e 0.316; the other column has 7.42 +- 0.15). Both read in the papers' text.
   The archive's own values, the centres of the priors, are 10.54 (HAT-P-2 b) and 7.52 (HD 118203 b), 20% wide in both arms: for HAT-P-2 b it pulls away from the published value.
4. **The prior is not what decides 3.** The archive's a/R\* is the centre of the prior in both arms (20% wide), so the pull of both posteriors from it is given in widths, and the circle's a/R\* is compared with g times the rule's.
5. Nothing else that reads the priors assumes a circle: the transit duration and shape that the checks before the fit use (`preflight`, the data's own ephemeris, the search of ADR 0060) agree with batman's for an eccentric orbit within 2%.
6. Mutations of each condition and of g fail a test.

**It is wrong if** any planet of the first list in 1 changes, or if a/R\* moves away from the published value in 3.

## First runs (2026-12-23, `~/DEV/firefly-runs/stack_1222`): criterion 3 is not met by HAT-P-2 b, so this version is not released
Both fits lost the transit at first and were repaired with `level_bound` (ADR 0057). Published: a/R\* 8.99 +0.39 -0.41.

| HAT-P-2 b | a/R\* | b | Rp/R\* |
|---|---|---|---|
| e and w held | 9.519 +0.045 -0.042 | 0.326 | 0.06863 +- 0.00009 |
| circle | 9.977 +0.126 -0.121 | 0.405 | 0.06900 +- 0.00016 |

| HD 118203 b (published 7.24 +- 0.15) | a/R\* | b | Rp/R\* |
|---|---|---|---|
| e and w held | 7.381 +0.010 -0.020 | 0.045 | 0.05495 +- 0.00007 |
| circle | 8.758 +0.017 -0.050 | 0.063 | 0.05494 +- 0.00008 |

**Criterion 3: not met**, because of HAT-P-2 b's Rp/R\*. **HD 118203 b meets all of it:** 0.9 combined errors from the published value with the rule and 9.6 with the circle, and Rp/R\* differs by 0.1 of its error.
**Criterion 4** (given, not judged): the posteriors lie 0.48 (rule) and 0.27 (circle) prior widths under the archive's a/R\* for HAT-P-2 b, 0.09 under and 0.82 over it for HD 118203 b. The circle's a/R\* over the rule's is 1.048 where g is 1.084, and 1.187 where it is 1.190.
The circle of HD 118203 b divided by g, which is what the second version reports, is 7.36.

For HAT-P-2 b:
- a/R\* with the rule is 1.4 combined errors from the published value and nearer to it than the circle's (2.4): met.
- **Rp/R\* differs by 4 of its errors where under 1 was asked: not met.** The circle's a/R\* is 1.048 times the rule's, where g is 1.084.

**The reason** (`diagnose_t0.py` in that folder: least squares on the detrended curves of both runs). TransitFit's last stage holds P and t0 fixed at the values combined from the first one. In an eccentric orbit the middle of the transit is not at conjunction, by an amount that depends on b, so a/R\*, b and Rp/R\* are tied to t0; in a circular one they are not.
With the mid-time free both orbits give the same Rp/R\* (0.0689 and 0.0689; 0.0690 and 0.0690), the same b (0.39, 0.39; 0.41, 0.41) and an a/R\* 1.080 times larger for the circle, on the curves of either run. In the run with the rule the fixed t0 was 34 +- 15 s off the best one, which moved a/R\* from 9.28 +- 0.11 to 9.52 and made its error 2.5 times too small.

**So the rule is right and holding e in TransitFit is the wrong way to use it.** Decision 2 of ADR 0064 (hold e and w in the transit fit) had not seen this.

## Second version: fit the circular orbit with the same transit, and convert (decided 2026-12-23, before its code and its runs)
**The rule (who is eccentric) does not change.** What changes is how it is used:
1. TransitFit fits a **circle**, whose priors are centred on the circular orbit that has the same transit: a/R\* times g with the same relative width, and the inclination that gives the archive's b (`shape_from_priors` has the formula). Nothing in TransitFit, the fold or the checks before the fit meets an eccentric orbit.
2. The posterior is converted sample by sample when it is summarised (ADR 0065): b and Rp/R\* stay, a/R\* is divided by g, and the inclination follows from b and the new a/R\*. **The archive's errors of e and w are added to the errors of a/R\* and the inclination, once and in quadrature**, which the first version could only mention. (Changed while coding, before any run: drawing e and w for each sample, as first written here, would count them once for each batch when several are averaged, the trap of ADR 0064.)
3. `posterior.csv`, the Results block, `spear.csv` and the inset hold the converted values and the run says so; TransitFit's own files hold the circle, and `orbit.json` in the zip has e, w, g and both. If the samples cannot be read nothing is converted, and the run says that its a/R\* is that of a circle.

This is route b of ADR 0064, rejected there because the circle would fight a prior centred on the archive's a/R\*; with the prior moved by g it does not.

| Rejected | Why |
|---|---|
| Freeing t0 in TransitFit's last stage | A change to the fork that moves every folded fit |
| Keeping e in the fit and correcting for t0 | Needs the scan of the diagnosis for each run |

**Acceptance test of the second version (before its code):**
- V1. The priors of the thirteen planets of criterion 1 are unchanged; those of HAT-P-2 b, HD 17156 b, HD 118203 b and K2-25 b have e = 0, w = 90, a times g and the inclination of the same b.
- V2. Noiseless transits of HAT-P-2 b's, HD 17156 b's, HD 118203 b's and K2-25 b's orbits (b of 0.3), fitted with a circle and converted, give a/R\* within 1.5%, Rp/R\* within 0.3% and b within 0.05 of what was put in. (ADR 0064 measured 0.4 and 1.1% for a/R\* at e = 0.5; e = 0.68 has not been looked at.)
- V3. The conversion agrees with the diagnosis on real curves: on the samples of a circular fit of HAT-P-2 b's saved curves, a/R\* within one error of 9.21 to 9.28, what a held orbit with a free mid-time gives.
- V4. One new real fit each of HAT-P-2 b and HD 17156 b, and of HD 118203 b, at most 32 curves, `seed` 1: a/R\* within 3 combined errors of the published value (HAT-P-2 b and HD 118203 b above; HD 17156 b 23.19 +0.32 -0.27 and Rp/R\* 0.07454 +- 0.00035, Nutzman et al. 2011, arXiv:1011.0440, HST transits and velocities fitted together, read in its abstract and Table 1 before the run), and nearer to it than the circle's a/R\* of the same fit. Rp/R\* needs no pair of runs now: it is the same number.
- V5. The conversion never turns a finished fit into a failed run, and mutations of g, b, the draws and the moved priors fail a test.

It is wrong if V1 shows any other planet changed or V4 fails for any planet.

**Results so far (2026-12-23):**
- V1, by the unit tests on the real archive rows: met; the dry runs are to be repeated.
- V2: **met** (`validation/eccentricity/round_trip.py`). At b of 0.05, 0.3 and 0.6 a/R\* comes back 0.13 to 0.49% low for the four orbits, Rp/R\* within 0.03% and b within 0.04. The circle's mid-time is off by what it should be: 59 s for HAT-P-2 b at b 0.3, where the fit to the real curves had 56.5 +- 5.5 s.
- V3: **met**: 9.977 of the circular run over g is 9.20 +- 0.11.

- V4: **met** (2026-12-23, 0.55.0 of this branch, `~/DEV/firefly-runs/orbit_1223`, all curves, 75, 46 and 57 min; a fit with no `curve_sample` has no use for a seed, so none was given):

| Planet | Curves | a/R\* | Published | Combined errors | Circle's a/R\* | Rp/R\* (published) |
|---|---|---|---|---|---|---|
| HAT-P-2 b | 24 | 9.20 +0.12 -0.11 | 8.99 +0.39 -0.41 | 0.5 | 9.97 | 0.06902 +- 0.00016 (0.07227 +- 0.00061) |
| HD 17156 b | 9 | 23.40 +0.39 -0.36 | 23.19 +0.32 -0.27 | 0.4 | 50.1 | 0.07404 +- 0.00023 (0.07454 +- 0.00035) |
| HD 118203 b | 18 | 7.36 +0.07 -0.09 | 7.24 +- 0.15 | 0.7 | 8.76 | 0.05493 +- 0.00007 (0.05538 +- 0.00023) |

HAT-P-2 b's Rp/R\* is 5 combined errors under Pal et al.'s, with the circle as with the rule: it is not a matter of the orbit, and is not explained here.

**All three first fits lost the transit** (S/N 91 to 372 in the data) and were made once more with `level_bound=0.05` (ADR 0057). The rule is not the cause: the runs of HAT-P-2 b and HD 118203 b with `fit_eccentricity=False` did the same. All are bright stars; it counts for ADR 0055.

**V1, dry runs:** **met** (`~/DEV/firefly-runs/dry_1223`, 0.58.0 against 0.59.0). For the 14 planets of the scoreboard the priors, the curves and the call to TransitFit are the same; for six of them the sentence on the eccentricity gives its reason, and nothing else differs. HAT-P-2 b, HD 17156 b and HD 118203 b get the moved priors, and with `fit_eccentricity=False` what they had. The joint fit of WASP-39 b is the same. Before the fit the three also gain: HD 17156 b's curves can be timed (9 of 9, none before), since the shape they are timed with is now that of its transit.

- V5: **met**. 19 mutations of g, b, the conversion, the moved priors, the errors and the rule: 18 were caught at once, and the one that was not (the fit's own error replaced by the orbit's) has a test now. The summary catches any error and says so, so a finished fit stays finished.

## Expected behaviour
`Eccentric orbit: the archive's e = 0.517 +- 0.0019 and w = 188 degrees would make the a/R* of a circle 8% too large. The circular orbit with the same transit is fitted, and its a/R* and inclination are converted at the end (ADR 0066). fit_eccentricity=False leaves it a circle.`

## What would make this wrong
- **An archive value that is wrong, or w in the other convention.** Codes differ by 180 degrees (Householder and Weiss 2022, arXiv:2212.06966), which turns g into about 1/g. For 23 of the 104 planets with two or more published solutions one of them gives a g more than 10% from the table's (HAT-P-11 b: 0.95 to 1.16). The rule cannot see this; the line it prints lets the user.
- The archive's composite row can take e from one paper and a from another.
