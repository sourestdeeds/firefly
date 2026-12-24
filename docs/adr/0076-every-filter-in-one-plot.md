# 0076: Every filter of a joint fit in one density plot

- Status: Accepted (0.64.0; written before the code; a prototype on one saved fit was made first and shown to the owner)
- Date: 2026-12-24

## Feature
A fit of several filters makes one density plot for each, because their depth, scatter and cadence differ (ADR 0006, 0013). None of them shows whether one orbit fits all of the data. This adds one more plot with every filter in it, a table of the combined curve and one line in the output, for any fit with two or more filters.

## Scientific basis
**No paper was read for this.** That a transit in two bands differs in depth and limb darkening is why the points cannot be pooled as they are. The average weighted by the inverse variance is standard; the ratio of the binned scatter to what white noise gives is the beta that the plots of each filter already show (`utils/binning.py`).

**Added at the owner's request on 2026-12-24, before the tests were run:** a second figure by mission, each in a colour of its own and with a panel of residuals on its own scale.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The dip of each filter, 1 - flux, is multiplied by one number, so that its model has the average depth of all | The data keep their own shape, noise and any offset in time | Adding the residuals to one model: it would look like a transit even if the data held none |
| The depth is the mean of the model's dip over a grid of phase, not over the data | HST has gaps | |
| A filter weighs as the inverse variance of its own noise, taken from the differences of points that are neighbours in phase | Quoted errors are too small for some data (ADR 0040) | The scatter of all its residuals, as this ADR first had it. The test of criterion 3 showed what that does: a precise filter at the wrong time looks noisy, loses its weight and hides (ratio 1.04) |
| Residuals are against each filter's own model | Limb darkening differs | |
| The colour is the density of the points weighted in the same way | 100,000 TESS points would hide 500 from JWST | |
| The axis follows the scatter of the data that carry the weight, and the plot says how many points are outside it | Ground data can scatter by more than the depth of the transit | |
| The share of each filter is printed on the plot and saved | An average that is 99% JWST says nothing of TESS, and a reader has to see that | |
| The inset gives a/R\* and b and no Rp/R\* | The depth of this plot belongs to no filter | |
| The verdict does not use it | No threshold has been tested | |
| `combined_curve.csv` and `combined_filters.csv` are written beside the plot | To look further into it | |

## Acceptance test (written before the code)
1. On HAT-P-26 b's saved fit with nine filters the binned residuals scatter by 0.8 to 1.3 times what is expected, as the prototype did (57 against 56 ppm in 5 minutes), and JWST and HST have over 95% of the weight.
2. Made-up data with two filters of different depth and limb darkening: the scaled models agree in mean depth to 1e-6, and the average of noiseless data returns the model.
3. A filter moved by a quarter of its ingress shows: the ratio is above 2 where that filter carries at least half of the weight. (The noise should have been stated: for two alike filters of 600 points the ratio is 10 at JWST's 130 ppm a point, 3.0 at 500 ppm and 1.2 at 2,000 ppm, where nothing can be seen.) A filter with 1% of it does not show, and the shares say so.
4. One filter, or none with a transit, gives no plot and no error. A failure is one line and the fit goes on.
5. The plots of each filter are the same files as before.
6. Mutations are caught.

## Results (2026-12-24)
1. **Met:** HAT-P-26 b's nine filters scatter by 53 ppm in 10 minute bins, 1.05 times what is expected; JWST and HST have 98% of the weight.
2. **Met** by the tests (mean depths equal to 1e-9). Noise-free data of two filters return the model of each exactly; their average differs from the drawn line by up to 4e-4 at a depth of 0.01, which is their limb darkening.
3. **Met with a changed weight.** As first written a filter was weighed by the scatter of all its residuals, and the test failed: see the table above. With the noise from neighbouring points the ratio is 10 and 3.0.
4. and 5. **Met** by the tests; the code of the plots of each filter is not touched except for the label of the axis and the row of the inset, which only the new plot changes.
6. 20 mutations: 16 caught at once, and tests added for the other four.

**Seen on two saved fits:**
- **WASP-39 b, TESS and JWST:** JWST's averaged residuals are 1.8 times what is expected, below the model before mid-transit (-210 +- 50 ppm) and above it after (+150 +- 50 ppm). TESS leans the same way with far less weight. A wrong mid-time would show at ingress and egress first, and does not. **Looked at again the same day:** the JWST residuals (NIRISS, MAST's white-light curve, fitted alone) do not drift but jump, by +326 ppm at phase -0.0047 (5.6 sigma), +308 at 0.0141 (5.3) and -392 at 0.0164 (6.7), from the means of 12 points on either side; the largest jump in white noise of that length is under 4.0 in 99% of cases. The third is after the transit (fourth contact is at 0.0146), so the planet is not the cause. Whether it is the instrument or how the curve was made was not looked into. Nothing in Firefly's baseline can follow a jump.
- **HAT-P-26 b:** JWST is 1.27 and HST 1.44 times what is expected, though all together give 1.05: averages of different missions partly cancel. The second figure shows what the first hides.

## Expected behaviour
`<planet> density combined.png` and `<planet> density missions.png` in the zip, copies in `firefly/plots/density/`, and one line in the output.

## Verification
Saved fits and made-up data. No published number is involved.

## What would make this wrong
- It is read as a depth, or as proof that every filter is good. The guide says neither, and the shares are on the plot.
