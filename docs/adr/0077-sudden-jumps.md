# 0077: Sudden jumps in a JWST light curve

- Status: Proposed (written before the code and before any curve but WASP-39 b's was looked at)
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

## Expected behaviour
For a JWST fit with a jump, a warning that names the filter, the time from mid-transit and the size.

## Verification
Published events, injected steps, and a look at each curve that is flagged.

## What would make this wrong
- A star spot crossed by the planet makes a bump with two fast sides, and a flare one. The warning says "jump" and not "mirror".
- A jump at ingress or egress is partly taken up by the fitted shape and so looks smaller.
