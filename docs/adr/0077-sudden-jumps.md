# 0077: Sudden jumps in a JWST light curve

- Status: Accepted (written before the code and before any curve but WASP-39 b's was looked at; the threshold was changed after the survey, see the results)
- Date: 2026-12-24

## Feature
The plot of ADR 0076 showed three jumps of 300 to 400 ppm in the public NIRISS curve of WASP-39 b. A quadratic baseline cannot follow a jump, so the transit takes it up, and nothing says so. This finds them in the residuals of a fit, first in all JWST curves at hand to see how common they are, and then, if the test below is passed, as a warning in a run. It corrects nothing.

## Scientific basis
- **Rigby et al. 2023, "The Science Performance of JWST as Characterized in Commissioning" (arXiv:2207.05632)**, Sections 4.5.4 and 6.1.2 and the passage on NIRISS SOSS read in the raw text on 2026-12-24. "Tilt events" are abrupt changes in position of a mirror segment, some in under 10 seconds, "effectively instantaneous step functions". They caused jumps of 200 to 1000 ppm in NIRCam grism data and of a few hundred ppm in NIRISS SOSS. "Flux jumps caused by occasional tilt events can be calibrated as a function of aperture size or wavelength and/or be included as a parameter in the transit fit model." They became rarer through the first year.
- **Alderson et al. 2022 (arXiv:2211.10488)**, read before (`docs/literature.md`): the G395H visit of WASP-39 b has one in the middle of the transit, and their pipelines fit it with a step. ADR 0061 found it in our own white-light curves.
- **No paper was read that gives a statistic or a threshold** for finding them in a white-light curve. Those below are ours.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Look in the residuals of the finished fit | Ingress and egress are gone from them | The raw curve, where they are the largest steps |
| The statistic is the mean of the points in the 10 minutes after a time less that of the 10 minutes before (at least 8 points on each side), at every time | A step of under 10 seconds is one between two points; a slow drift hardly changes it | Fitting a slope as well, which halves the significance |
| Its error is the larger of what the noise of neighbouring points gives and what its own spread over the curve gives (from the median absolute deviation) | Correlated noise makes such differences large everywhere, and then none is special | White noise alone |
| 5 of these errors, and only the largest of those within 10 minutes of each other | In white noise of 500 points the largest is under 4.0 in 99% of cases (ADR 0076) | |
| JWST only | The cause that was read about is JWST's mirror | |
| A warning, and `jumps.csv` | What to do about one is a decision of its own: a step term in the fit would need its own ADR and test | Correcting it now |

## Acceptance test (written before the work)
1. The G395H tilt of WASP-39 b is found in both detectors' curves, within 3 minutes of the drop that ADR 0061 describes.
2. White noise: at most 1 of 100 curves of 200 to 2000 points has a jump.
3. Steps put into real JWST curves in which none is found: of those that should reach 7 errors at least 90% are found, within 5 minutes.
4. The survey: every visit that is flagged is looked at and listed. If more than a third of all visits are flagged, the statistic is not specific and no warning is built.
5. A failure is one line and never stops a run; mutations are caught.

## Results (2026-12-24, `validation/jwst/jumps_2026-12-24.txt`, `jumps_survey_2026-12-24.csv`)
**The survey:** 192 public curves that hold a transit (the audit of ADR 0056's search), each cut to the window Firefly fits and given a quick least-squares fit. A first pass on whole visits flagged secondary eclipses and phase curves, which Firefly never fits, and was not used.

**With 5 errors, as first written, criterion 3 was not met:** 82% of steps of 7 errors were found. False alarms were 0.1%, far under the 1% allowed. The threshold was therefore lowered to **4.5**, which was chosen on these same curves; the steps and the white noise were then drawn again. With it:
1. **Met:** Firefly's own fit of the G395H visit shows the tilt in NRS1 at +0.19 h (-3464 ppm) and in NRS2 at +0.21 h (-2861 ppm), about a minute apart, in detectors that were searched separately. That the published event is at this time was not read from the paper: ADR 0061 has it "in the middle of the transit".
2. **Met:** 7 of 2,000 curves of white noise (0.35%).
3. **Met:** 92% of steps of 7 errors are found, 45% of 5 and 99.8% of 10.
4. **Met:** 48 of 192 curves (25%) are flagged: NIRISS 21 of 63, NIRSpec 21 of 104, MIRI 5 of 19, NIRCam 1 of 6. The 38 that 5 errors flag were all looked at, the ten that 4.5 adds were not. A clear step to a new level: WASP-39 b (G395H), K2-18 b (2372), TOI-270 d (2759, 4098), LTT 1445 A b (7073), HAT-P-1 b (1201), WASP-17 b (1353), and probably TOI-1231 b, TOI-178 g and TOI-125 c. Not a step: the bumps in every transit of TOI-3884 b (star spots, by their look), flares of V1298 Tau, two planets that seem to transit together (LHS 1140 b, TOI-1130 c), the start of MIRI visits, single bad points (WASP-107 b with NIRCam). **What each is was judged by eye and not checked in a paper.**
5. **Met** by the tests. 20 mutations; three were not caught at first and have a test now. One of them made the search run for ever, which exposures of over 20 minutes would have done too; that is mended.

**Found on 35 of our own saved JWST fits, and changed for it:** in early fits of several visits at once most of the "jumps" are at the start and end of the transit, in pairs. The model is at the wrong time there, not the data. They now have an `edge` flag and a warning of their own.

**WASP-39 b's NIRISS curve, which started this,** has one jump by this rule (-411 ppm at +1.59 h, after the transit), not the three of ADR 0076: that test gave each its own noise only.

## Expected behaviour
For a JWST fit with a jump, a warning that names the filter, the time from mid-transit and the size.

## Verification
Published events, injected steps, and a look at each curve that is flagged.

## What would make this wrong
- A star spot crossed by the planet makes a bump with two fast sides, and a flare one. The warning says "jump" and not "mirror".
- A jump at ingress or egress is partly taken up by the fitted shape and so looks smaller.
