# 0003: Transit duration estimate for the SPEARNET archive

- Status: Accepted
- Date: 2026-12-06

## Feature
`fit_ttv=True` and `archive='spearnet'` take their priors from `firefly/data/spear.csv`,
which has no transit duration. Firefly estimates one (`t14`, minutes) to decide how
much light curve to cut around each transit. The estimate was wrong.

## Scientific basis
For a central transit on a circular orbit the total duration is about
(Rp + R*) / (pi a) x P. The exact expressions, with impact parameter and inclination,
are in Winn, "Transits and Occultations" ([arXiv:1001.2010](https://arxiv.org/abs/1001.2010)),
and Seager and Mallen-Ornelas ([arXiv:astro-ph/0206228](https://arxiv.org/abs/astro-ph/0206228)).
Both ids and titles were checked against the arXiv API on 2026-12-06; neither paper was
read for this record, so the formula above is the standard approximation and is not
quoted from them. Neither is a SPEARNET paper, and no SPEARNET source for this step
was found.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Convert `pl_radj` to Jupiter radii before the estimate: Rp = (Rp/R*) x R* | In the SPEARNET table `pl_radj` holds the fitted Rp/R* (`FitResults.parameters` writes it there), so 0.16 was read as 0.16 Jupiter radii | Renaming the column, which would change a data file users may have |
| Keep the central-transit approximation | It only sets the cut window, which also has `cutoff` and `window` margins; no impact parameter is available | The full formula with an assumed impact parameter |

## Expected behaviour
For WASP-43 b the estimate was 78 minutes and is now 91 minutes (the NASA archive
gives about 69 minutes, since a real transit is not central). It is an upper estimate and
the cut window is a little wider. Only `archive='spearnet'` and `fit_ttv` runs change.

## Verification
`test_spearnet_duration_uses_a_radius_not_a_radius_ratio` fails on the old code and
passes on the new. Not verified: the effect on TTV results beyond the one WASP-43 b run
in `docs/wasp43b-report.md`.
