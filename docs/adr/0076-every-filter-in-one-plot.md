# 0076: Every filter of a joint fit in one density plot

- Status: Proposed (written before the code; a prototype on one saved fit was made first and shown to the owner)
- Date: 2026-12-24

## Feature
A fit of several filters makes one density plot for each, because their depth, scatter and cadence differ (ADR 0006, 0013). None of them shows whether one orbit fits all of the data. This adds one more plot with every filter in it, a table of the combined curve and one line in the output, for any fit with two or more filters.

## Scientific basis
**No paper was read for this.** That a transit in two bands differs in depth and limb darkening is why the points cannot be pooled as they are. The average weighted by the inverse variance is standard; the ratio of the binned scatter to what white noise gives is the beta that the plots of each filter already show (`utils/binning.py`).

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The dip of each filter, 1 - flux, is multiplied by one number, so that its model has the average depth of all | The data keep their own shape, noise and any offset in time | Adding the residuals to one model: it would look like a transit even if the data held none |
| The depth is the mean of the model's dip over a grid of phase, not over the data | HST has gaps | |
| A filter weighs as the inverse variance of its own residuals, not of its quoted errors | Quoted errors are too small for some data (ADR 0040) | |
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
3. A filter moved by a quarter of its ingress shows: the ratio is above 2 where that filter carries at least half of the weight. A filter with 1% of it does not show, and the shares say so.
4. One filter, or none with a transit, gives no plot and no error. A failure is one line and the fit goes on.
5. The plots of each filter are the same files as before.
6. Mutations are caught.

## Expected behaviour
`<planet> density combined.png` in the zip, a copy in `firefly/plots/density/`, and one line in the output.

## Verification
Saved fits and made-up data. No published number is involved.

## What would make this wrong
- It is read as a depth, or as proof that every filter is good. The guide says neither, and the shares are on the plot.
