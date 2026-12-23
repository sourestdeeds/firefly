# 0071: Check the priors and the result by independent ways

- Status: Proposed (written before any code; the owner's idea, 2026-12-23, after ADR 0031's reading of Janiak et al. 2026)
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

Steps 2 and 3 get their tests here before their code.

## What would make this wrong
- Two ways that share a source and agree for that reason. The table above says what is shared; the console must not count such an agreement as support.
- Too many rows: a user who sees a disagreement in every run stops reading. The archive's inclination would do that for half of all planets, so it is compared through the duration, and against the data, not against the archive's own duration.
- A duration measured on a transit distorted by the fit's own baseline.
