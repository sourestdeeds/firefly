# 0013: The density plot: model line, colours and binned scatter

- Status: Accepted
- Date: 2026-12-07

## Feature
Three faults of the folded density plot showed on the first real HST fit (ADR 0012, WASP-43 b,
161 points from three WFC3 visits). The model line was straight segments across the data's
gaps, its colours showed nothing, and the binned scatter depended on a number the user passes.
This also pairs the error bars with their points, which they were not.

## Scientific basis
- The comparison of binned residual scatter with its white-noise expectation as a test for correlated noise
  (the beta factor): Winn et al., [arXiv:0804.4475](https://arxiv.org/abs/0804.4475) (The Transit Light Curve
  Project. IX; **raw text read 2026-12-07**, `docs/reference-values.csv`). Their Eq. 2 is
  sigma_N = sigma_1 / sqrt(N) x sqrt(M / (M - 1)), with the factor sqrt(M/(M-1)) added in a footnote
  because earlier analyses neglected it; beta is the factor by which the binned scatter exceeds it. They take
  the median over averaging times of 15 to 30 minutes, and say beta rises to an asymptote at about
  10 minutes. **We use a single 10 minute bin**, the lower end of that range, which is a deviation.
- No published precedent for colouring by epoch was sought; it is a plotting choice.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **The density plot draws the model on a fine grid** (`results.read_model_curve`), not through the data phases | Found on the first real HST fit: the fitted curves hold the model only at the data phases, so the line was straight segments across the occultation gaps and the sparse ingress and egress, where TransitFit's own plot (1000 points per curve, read from `output_handler.py`) is smooth. TESS data are dense enough that the problem never showed. The model is rebuilt with batman from `summary_output.csv` (P, a/R*, inc, ecc, w, the filter's Rp/R*, u0, u1, quadratic) and **only used if it reproduces the model column of the fitted curves to 1e-5**; on the WASP-43 b fit it does to 7e-14. Anything else (another limb-darkening law, a fit with unfolded epochs that differ, a missing file) falls back to the old line. `filter_N_summary.csv` is not used: in folded mode it is the pre-fold retrieval of that filter alone (`retriever.py`, "Running pre-folding retrievals"), a separate fit (a/R* 4.75 against 4.47 in the folded fit), and it does not reproduce the curve (0.0007 off) | Interpolating between points (wrong across a gap); using `filter_N_summary.csv` |
| Points are coloured by epoch, with a legend, when the filter has fewer than 1000 points or more than 12 epochs; otherwise by density as before | The density is a 2D histogram with `n_bins` cells on each axis, `n_bins` being the phase range over the cadence: about 125 x 125 = 15,000 cells for the 161 points, so each point sits alone and the colour is the spline's interpolation of an empty grid. Colouring by epoch shows what the question is for a few visits, whether one drives the scatter (visit 1 sits low in the transit on the WASP-43 b fit). Many epochs would not fit a legend | A Gaussian KDE for the dense case: 2D, O(points x points) for tens of thousands of TESS points, and it would change every TESS figure |
| The residuals are binned to a fixed 10 minutes (`BIN_MINUTES`), whatever `cadence` says; `cadence` now only sets the density grid | The binned scatter changed with the cadence passed (0.000096 and 0.000117 on the same fit), and a 112 s bin is one exposure, so nothing was binned. A fixed width means the same for every mission. The box says the width | Keeping the cadence-sized bins |
| The text box also shows beta, the binned scatter over what white noise gives for the bins' mean count | One number says whether the residuals are correlated. On the WASP-43 b fit it is 3.05: the ingress misfit that is visible in the residuals | Leaving it to the eye |
| `bin_curve` replaces TransitFit's `LightCurve.bin` for the residuals | It returns the points in each bin, which beta needs; it is the same weighted mean (1/error^2) | Calling `LightCurve.bin` and counting separately |
| The error bars are sorted with their points | They were left in phase order while the points were sorted by density, so each bar belonged to a different point. Found while reading the code for this change; the bars are drawn faint, which hid it | Leaving it |
| White binned markers are black when points are coloured by epoch | They were invisible on the pale background | |

## Expected behaviour
Dense fits (TESS) keep the density colours and colour bar; **their binned scatter changes**
because the bin is now 10 minutes, not the cadence (120 s for TESS), so the `Binned Sigma` of
the sensitivity table and the numbers quoted in earlier reports move. Sparse fits show epoch
colours and a legend. `density_scatter` still returns the same four numbers.

## Verification
- The model line: 6 of the tests in `tests/test_density_model.py` (on the curves of that fit, fixture `tests/fixtures/wfc3_fit`, our own TransitFit output): the rebuilt model equals the fitted column, the fine model dips before the first exposure in transit and a chord would miss it by more than 1e-3, a perturbed model or a non-quadratic fit falls back, the filter picks its own depth. Breaking the check or the wiring failed the tests. The figure was rendered and compared with TransitFit's: same curve. Not checked: a multi-filter fit, or a fit in `all` mode, where the fallback is expected for some.
The rest of `tests/test_density_model.py` (13 tests in all, real fit curves): the colour switch in both
directions, error bars paired with points after the density sort, fixed bin width whatever
the cadence, weighted bins with empty bins dropped, beta 1 for white noise and above 3 for
correlated noise, beta against its formula on the real fit (3.05), and all four figures
written in both colourings. Breaking the pairing, the fixed width, the switch and the
weights each failed a test. The WFC3 figure was rendered and looked at.

A real TESS figure was rendered from the TESS filter of the joint WASP-39 b fit of 2026-12-06
(8 epochs, 3596 points, 120 s): density colours with the colour bar, the fine model line (the
fit's `summary_output.csv` reproduces the model column), beta 1.21, and **a binned scatter of
0.000497 where the old 120 s bins gave 0.000908** (unbinned 0.002409). The reports and README
output that quote the old binned scatter were not regenerated.

Not verified: a multi-filter or `all`-mode fit, where the model line is expected to fall back
for filters whose parameters are not in `summary_output.csv`.

## Amendment, 2026-12-24 (0.64.0): points fade away from the dense ones (the owner)
Where the points are coloured by density, a point is as opaque as its density is a share of the largest (at least 5%), and its error bar fades with it, without caps. The owner asked for it on seeing the plot of every filter (ADR 0076) and chose it from four drawings of one fit.
- **Checked on six planets** of 8 to 224 transits: the middle point is drawn at 20 to 39% and the densest twentieth at 43 to 67%, so one rule suits them.
- **Points coloured by epoch do not fade:** they are few, and each counts.
- **What it costs:** an outlier is harder to see. The histogram, the scatter and beta still hold every point.
