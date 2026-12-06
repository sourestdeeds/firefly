# 0006: Centre the density plot window on the transit

- Status: Accepted
- Date: 2026-12-06

## Feature
The density plots (and the residual statistics and observed depth taken from the same
points) were sometimes not centred on the middle of the transit, unlike TransitFit's
folded plots. In the WASP-39 b TESS run the density plot ran from phase -0.088 to
+0.107 around a transit centred at 0, while the folded plot runs from -0.17 to +0.18.

## Cause
`read_fitted_lc` cut the points by position in the phase-sorted array: it kept
2.5 x the number of in-transit points on each side of the transit. The points are not
spread evenly in phase (each curve covers a different stretch around its transit, and
some are cut short by gaps), so equal numbers of points either side of the transit
are different phase distances. In that run there were 3,089 points before the transit
and 2,879 after, over similar phase ranges, and the window ended 0.073 before the
transit and 0.092 after it.

## Scientific basis
None: this is a presentation fix with no new method. TransitFit's own folded plots
are centred on the fitted mid-time; the density plot now keeps the same symmetry.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Crop in phase, symmetric about the middle of the fitted transit, half-width of 3 transit durations (the old window's width when points are even) | The frame is centred by construction | Keeping the point-count window |
| If the data do not reach that far on both sides, use the shorter side's reach for both | Stays centred | Clipping each side separately |
| If the data do not reach one transit width either side of the middle, keep everything | As before: the transit is at the edge of the data | Cropping through the transit |

## Expected behaviour
Density plots are symmetric about phase 0 and show the same amount of baseline on
both sides. The residual scatter, binned scatter and observed depth written to the
summary table are computed from those points, so they change slightly (for
WASP-39 b the window went from 3,935 to 3,589 points before outlier clipping).

## Verification
Two tests (a frame centred with uneven point density, and the edge case). Parity keeps
the old crop switched on, so the rest of the plotting code is still compared against
the old output. The validation fits (WASP-39 b and WASP-43 b, 2026-12-06) were
started before this change and so drew the old window. The saved WASP-39 b TESS fit was
redrawn with the new code: the frame now runs from -0.088 to +0.088, symmetric about
phase 0, with 3,589 points (it was -0.088 to +0.107).
