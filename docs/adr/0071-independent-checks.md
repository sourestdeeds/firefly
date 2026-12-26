# 0071: Check the priors and the result by independent ways

- Status: Accepted (0.61.0; written before any code; the owner's idea, 2026-12-23, after ADR 0031's reading of Janiak et al. 2026). Criterion 1 of step 3 is not met, criterion 2 of step 1 in part
- Date: 2026-12-23

## Feature
Each quantity of a fit is obtained in more than one way, from sources or methods that do not share the same assumption, and the run says where they disagree: before the fit for the priors, after it for the result.

## Scientific basis
- **Janiak et al. 2026** (doi 10.1093/mnras/stag2198, read whole) is the case for it: a fit of 42 TESS transits gave a/R\* 4.35, i 89.3 and Rp/R\* 0.108 with small errors, and a transit 0.25 h longer than the one in the data (ADR 0031).
- The relations are textbook ones already cited in the code: Kepler's third law, the duration of a transit (Winn 2010, arXiv:1001.2010), g for an eccentric orbit (Dawson and Johnson 2012, arXiv:1203.5537).
- **No published support** for the thresholds below: they are ours, from the numbers in the next section, and are to be tested on fits that were not used for them.

## What was measured first (2026-12-23, `validation/crosscheck/first_look.py`)
**The archive often contradicts itself.** A row of NASA's composite table takes its values from several papers:
- a/R\* from the row's a and stellar radius is more than 10% from what Kepler's third law gives with the row's mass, radius and period for 4.0% of 5,593 planets (more than 5% for 10.9%).
- The duration that follows from the row's a/R\*, inclination, Rp/R\* and orbit is more than 10% from the duration the row states for 49.8% of 3,624 planets, and for 563 planets the row's values give no transit at all. The inclination does most of it: it is given too coarsely, or is from another paper than a.

**The duration of the fitted transit is a sharp test.** Of our own saved fits that have a transit, leaving out stand-ins and simulated planets, nearly all of the sound ones are within 4% of the stated duration. More than 5% off are, besides WASP-43 b, fits that are known to be wrong: HAT-P-26 b with every mission, which did not converge and **which no check of ours had noticed** (1.22 and 1.25), the early folded JWST fits of WASP-39 b with a/R\* 10.3 to 10.5 (1.05 to 1.06), KELT-11 b and 55 Cnc e in the shallow experiments; and two of HD 3167 b (0.94, 0.95).
**WASP-43 b is the false alarm:** 1.06 to 1.11 in all 30 fits, because the archive's duration is off. So the stated duration cannot be the only yardstick; the one seen in the data has to be the first.

## The ways, and what they share
| Quantity | In use now | A second way | Independent? |
|---|---|---|---|
| Period, t0 | ExoClock and NASA, and the lightcurves themselves (ADR 0015, 0025) | done | Yes |
| Depth | Archive's Rp and R\*; the depth in the data before the fit (ADR 0054) | done | Yes |
| **Duration** | The archive's, for the window alone | **Measured in the folded data** with no archive geometry; computed from the prior's a/R\*, i and Rp/R\*; the fit's | Data and archive: yes |
| **a/R\*** | The archive's a and R\* | **Kepler's third law** with the star's mass and radius (built, ADR 0051); the TESS Input Catalogue's star | Partly: the same star can be behind both |
| **Eccentricity** | The archive's | **`velocities()`** (ADR 0067); and the transit's density against the star's | Velocities: often the same data as the archive's paper, refitted. Density: yes |
| Limb darkening | LDTk | The fitted coefficients against LDTk's and the edges of the law | Partly |
| Gravity of the planet | - | `velocities()` with the fitted transit, against the archive's mass and radius | Partly |
| The whole fit | One TransitFit run | The fast fit of ADR 0045 (another optimiser, another baseline); a second run | Data shared, method not |

## Decisions
| Decision | Why |
|---|---|
| **A check never feeds a prior in the same run** | A value used as a prior and as its own check always agrees |
| It is advice: it changes nothing and stops nothing | As ADR 0054; a rule that acts needs its own evidence |
| One table, "Cross-checks", before the fit and once more after it, silent rows left out | The owner asked for a console that is short; only what disagrees gets a sentence |
| Disagreement is given in percent and in errors, with both sources named | A user can look them up |
| The duration comes first (step 1) | It has the evidence above, needs no download, and is what a lightcurve measures best |
| `velocities()` is asked only with `cross_check='full'` (step 3) | 45 MB once and half a minute a planet, and nothing for most planets |

## Steps
1. **Duration:** measured in the data before the fit, compared with the archive's stated one and with that of the priors; after the fit compared with the fit's. A reason in the verdict.
2. **a/R\*, limb darkening and the fast fit:** the archive's a/R\* against Kepler's third law; coefficients at the edge of the law; the fast fit's geometry against TransitFit's.
3. **`velocities()`:** its eccentricity against the one the priors used, and the gravity.

## Acceptance test of step 1 (before its code)
1. **It measures:** on simulated transits put into real TESS curves (the injections of ADR 0050), the duration from the data is within 3% or 3 of its errors for 90% of those with S/N of 20 or more and b under 0.8, whatever duration the archive states within a factor of 1.5.
2. **It finds the known failures:** the HAT-P-26 b fit with every mission, the WASP-39 b fits with a/R\* under 10.6 and Janiak et al.'s TESS-only solution of HAT-P-36 b are flagged.
3. **It is quiet otherwise:** of the scoreboard's fits (ADR 0023) that are near the published values at most one in twenty is flagged, WASP-43 b's not among them.
4. **It changes nothing:** the same priors, curves and call as before, by the dry run.
5. A failure of the check never stops a run, and mutations of the duration, the comparison and the threshold fail a test.

### Results of step 1 (2026-12-23, `validation/crosscheck/score_duration.py`)
The measurement is a trapezoid with a curved floor fitted to the folded curves (`analysis/duration.py`), put right for limb darkening, which softens the edges and makes a trapezoid read 2 to 4% short (8% for TrES-3 b, which grazes). The verdict asks for a gap of more than 5% and 3 errors, the line on the archive's stated duration for 10%.

1. **Met:** of 160 transits put into real TESS curves, 111 have S/N of 20 or more and b under 0.8, and 99.1% of these are within 3% or 3 errors (90% asked), with first ideas 1/1.5, 1 and 1.5 times the truth. Two thirds are within 0.8%. None would be a false alarm.
2. **Partly met.** Flagged: the HAT-P-26 b fits with every mission (1.21 and 1.25), one of the three WASP-39 b fits with a/R\* under 10.6, and Janiak et al.'s TESS-only solution (1.11, worked out from their numbers). **Not flagged: the other two WASP-39 b fits**, a/R\* 10.27 and 10.28, whose transit is 3.9% too long: 35 errors, but under the 5%. The limit is left where it was written; a wrong geometry can keep nearly the right duration, and then this check is blind.
3. **Met:** none of the scoreboard's 41 fits near the published values is flagged, nor any of WASP-43 b. Of all 145 saved fits near them 4 are (2.8%), each for the PRISM curve of WASP-39 b, which is known to be bad (ADR 0061).
4. **Met** (`~/DEV/firefly-runs/dry_1224`, 0.60.0 against 0.61.0): for the 14 planets of the scoreboard, HAT-P-2 b, HD 17156 b and HD 118203 b, two of them again with `fit_eccentricity=False`, and the joint fit of WASP-39 b, the priors, the curves and the call to TransitFit are the same, and the only lines that differ end in the new "lasting X h".
5. **Met:** 15 mutations, 14 caught at once, and a test added for the other (the error not enlarged by correlated noise). Nothing it raises reaches the run.

**What the saved fits showed that the simulations had not:** the first version held the middle of the transit at the predicted time. For precise JWST curves whose prediction was minutes off it read 318 minutes for 172, and 26 sound fits were flagged. The middle is now fitted.

**What it says of the archive:** WASP-43 b's transit lasts 75.0 minutes, the archive states 69.6. HAT-P-36 b's lasts 2.23 h, as the archive states.

## Step 2: a/R\* from the star (decided 2026-12-23, before its code)
**What was looked at** (`validation/crosscheck/star_look.py`, the saved fits without the simulated ones): Kepler's third law with the star's mass, radius and the period gives a/R\* to about 4.5%. It is off by more than 10% and 3 errors for all nine bad fits of 55 Cnc e and for HD 3167 b at 2.80, **none of which the duration check sees**, and for none of the 145 fits near the published values.
With NASA's star alone WASP-12 b was a false alarm (2.77 with its eccentricity taken as real, 2.90 without, 3.08 from the Open Exoplanet Catalogue, 3.26 fitted).

**The stars disagree too:** NASA and the EU archive differ by more than 10% in this number for 9.2% of 4,238 planets, NASA and the OEC for 4.9% of 4,225. About half of the values are identical, so copies of one source, and count as one.

| Decision | Why |
|---|---|
| A fit is questioned only if it is more than 10% and 3 errors from **every** star of NASA, EU and OEC, which Firefly downloads already | One wrong star must not question a sound fit |
| The error is that of the star, with the floors of ADR 0051 (5% in mass, 4.2% in radius) | A star's quoted error is often too small |
| The a/R\* compared is that of the true orbit: a circular fit of a planet with a significant eccentricity is divided by g first | Otherwise every eccentric planet is questioned |
| Not with `a_prior_width='star'` | The prior would check itself |
| The archive's own a/R\* gets a note before the fit under the same rule | It is the prior's centre |
| **Limb darkening is written to `verdict.json` and is no reason** | 14 fits have a coefficient at an edge, all near the published values: it would question one sound fit in ten |

**Acceptance test of step 2:**
1. By the package's own code on the saved fits: at least 9 of the 10 bad fits above are questioned, and at most 1 in 50 of those near the published values.
2. **On fits that were not finished when this was written** (the rest of `bound_1222` and the two of HAT-P-36 b): none that is near the published values is questioned for this reason.
3. The three eccentric planets of ADR 0066 are not questioned.
4. The same priors, curves and call as before, by the dry run; a missing or broken star never stops a run; mutations are caught.

### Results of step 2 (2026-12-23, `validation/crosscheck/score_star.py`)
1. **Met:** all ten bad fits are questioned (the nine of 55 Cnc e and HD 3167 b at 2.80), and none of the 145 near the published values. Three fits that the duration check finds as well are also questioned (HAT-P-26 b twice, KELT-11 b).
2. **Met so far:** none of 13 fits that finished afterwards is questioned (the twelve of the core-sharing test, HD 3167 b at 4.36 and 4.54 among them, and Kepler-7 b with `level_bound`). The two of HAT-P-36 b finished on 2026-12-24 and are not questioned either (a/R\* 4.87, the star 4.93 and 4.67; their transit lasts 2.23 h, in the data 2.225 +- 0.007 h). The last of `bound_1222` are still running.
3. **Met:** none of the fits of the three eccentric planets.
4. **Met**, the same dry runs. 15 mutations: 12 caught at once, and tests added for the three others, two of which would have let the check be unplugged from the run.

**Caught by neither check** in the saved fits: HAT-P-26 b at a/R\* 9.1 to 11.1 (the star's own error is 12%), and fits of KELT-11 b and KOI-94 d that are far from the published values in the radius or the inclination and not in a/R\*.

## Step 3: the eccentricity from the velocities (decided 2026-12-23, before its code)
Only for a planet whose result is converted to the archive's eccentric orbit (ADR 0066), where a wrong eccentricity puts a/R\* off and nothing else shows it, and only with `cross_check=True`, off by default: it needs 45 MB once and half a minute a planet. `velocities()` is run, and the g of its orbit compared with the one that was used. It changes nothing.

It is a weak check, and the console says so: the archive's value is often from the same velocities.

**Acceptance test of step 3:**
1. For HAT-P-2 b, HD 17156 b and HD 118203 b the two values of g agree within 3% or 3 errors.
2. With the archive's omega turned by 180 degrees, as some codes give it, all three are said to disagree.
3. Without `cross_check=True`, and for a planet that is not converted, nothing is asked of any server.
4. A failure or no velocities is a line, and the fit goes on; mutations are caught.

**Results of step 3 (2026-12-23, `~/DEV/firefly-runs/dry_1224/velocities.py`).**

| Planet | g of the archive's orbit | g of `velocities()` | Archive's omega | Omega turned by 180 degrees |
|---|---|---|---|---|
| HAT-P-2 b | 1.084 +- 0.002 | 1.047 +- 0.009 | **disagree** (3.5%, 3.9 errors) | disagree |
| HD 17156 b | 2.139 +- 0.017 | 2.149 +- 0.013 | agree | disagree |
| HD 118203 b | 1.190 +- 0.012 | 1.201 +- 0.026 | agree | disagree |

**Criterion 1 not met: HAT-P-2 b is a false alarm.** The archive's value is the more likely one: 95 velocities of HIRES and SOPHIE with a quadratic trend gave 1.086 (`docs/radial-velocity-research.md`), and the converted a/R\* of 9.20 is 0.5 errors from the published value (ADR 0066). The cause was already known (ADR 0067; corrected here on 2026-12-24, the first version of this text guessed at two older instruments): the offset that `velocities()` allows each night, which keeps noise from passing for an eccentricity, moves omega of HAT-P-2 b from 187.3 to 191.5 degrees, against a published 187.0. The thresholds are not changed to fit. Instead the warning no longer says that the archive is at fault, and the guide names this case. **Criterion 2 met.** Criteria 3 and 4 met: `tests/test_orbit_check.py`, with `velocities` replaced; of 14 mutations 13 were caught at first, and a test of the error of e was added for the last.

## What would make this wrong
- Two ways that share a source and agree for that reason. The table above says what is shared; the console must not count such an agreement as support.
- Too many rows: a user who sees a disagreement in every run stops reading. The archive's inclination would do that for half of all planets, so it is compared through the duration, and against the data, not against the archive's own duration.
- A duration measured on a transit distorted by the fit's own baseline.

## Amendment (2026-12-26, written before the code): the duration is not used under an S/N of 20 (**rejected: 2 not met**)
**Why.** Step 1 was tested, and met its criterion, for transits with an S/N of 20 or more. The code measures and uses the duration from an S/N of 7.1, the limit for a transit to be seen at all. The 96 injections of ADR 0050 show what it does below: right within 3% or 3 errors for 5 of 14, and eight fits questioned, each for a wrong duration. The limit is the one of the test above, not one chosen on these injections.

**What changes.** Under an S/N of 20 no duration is stated, compared with the archive's, or read by the verdict. Nothing else.

**Test:**
1. On the injections (worked out from the saved runs) the verdict still questions fits over 3 errors off at least twice as often as the others, in both arms (criterion 3 of ADR 0050).
2. The known failures of criterion 2 above that are flagged stay flagged, and none of the scoreboard's fits near the published values is newly questioned.
3. The dry run gives the same priors, curves and call; mutations of the limit are caught.
A fit that is far off and was questioned for the duration alone will no longer be: how many is reported.

**Result (2026-12-26): not adopted.**
1. Met. Fits over 3 errors off would be questioned 3.8 times as often as the others in the default arm, as now, and 2.7 times with the star's prior (3.2 now). Five fits of that arm would no longer be questioned, two of which are far off.
2. **Not met.** Of the saved fits, six far from the published values are flagged now and one would be with the limit. The three of HAT-P-26 b with every mission, which the check was made for, have an S/N of 12.5 in the filter that decides, and there the measured duration is right (148 minutes; the archive's 2.46 h are 147.6).
3. Not reached. The limit itself was built and its mutations caught, and it was taken out again.

**What was learned.** The S/N does not separate the right from the wrong: HD 3167 b's duration is wrong at an S/N of 12.8 and HAT-P-26 b's right at 12.5. What is particular to HD 3167 b is not known; its depth is 300 ppm, and slow variation of the star of that size next to a transit would make it look longer. Until that is understood a question about the duration of a very shallow transit is weak evidence, and the page on the results says so.
