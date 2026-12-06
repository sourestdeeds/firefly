# 0005: List the JWST modes in a fit, and what the 45 s offset is

- Status: Accepted; the diagnosis of the two problems is corrected by [0010](0010-fold-only-when-the-period-can-be-measured.md)
- Date: 2026-12-06

## Feature
Two open problems with JWST fits. (1) `mission='jwst'` with every instrument gave
a/R* 10.49 on WASP-39 b where NIRISS alone gives 11.44, with nothing in the output to
say why. (2) The joint TESS + NIRISS fit leaves a timing offset on the NIRISS curve.
Neither needs a new method; this record says what was measured, and adds the one
change that is justified: tell the user what is going into the fit.

## Scientific basis
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139) (SPEARNET): fitting
  several instruments with shared P, t0, a and i is the method; the paper does not
  say how to judge whether one instrument's curve is fit to include.
- No published source was found for a quality gate on the pipeline's white-light
  (`_whtlt`) product, so none is added.

## Measurements (2026-12-06, WASP-39 b, TransitFit 4.3.0)
**Timing.** TESS times are BJD_TDB (the TESS csv holds JD). JWST times are the `BJD_TDB`
column plus 2400000.5, also JD in TDB. So there is no time-scale mismatch.
- TESS-only ephemeris (P 4.0552774, t0 2455342.9721) projected 1096 orbits to the
  NIRISS epoch lands 37 s from the NIRISS-only t0. Its own uncertainty there is
  ± 202 s, so they agree (0.2 sigma).
- The joint fit puts the NIRISS dip 19 s from the NIRISS-only t0 (the NIRISS-only
  t0 error is 1.7 s). The joint t0 error is 11 s. So the shared ephemeris, pulled by
  the TESS data, sits about 1.7 sigma of its own error from where NIRISS alone puts
  it. The earlier "about 45 s" was read off a plot; the fitted parameters give 19 s.
  **Correction (ADR 0010):** the per-filter fits of the joint run put NIRISS 134 s (3.6
  sigma of its own fit, with the period 3.1 sigma) from the ephemeris the curves were folded
  with, so this offset is largely the folded-mode artefact, not only the shared ephemeris
  being pulled by TESS. The "not a bug" reading above was too generous.
- With one projected ephemeris, a grid fit of all six all-instrument curves puts
  every mid-time within 26 s of the prediction (grid step 8.6 s) (NIRCam 26 s, G235H 17 s, G140H 9 s,
  MIRI 9 s, PRISM 0 s, NIRISS 0 s). The earlier suggestion that G140H and G235H were
  offset in time is not supported.

**Quality.** Point-to-point scatter as a fraction of flux: NIRISS 2.2e-4, G235H
1.8e-4, G140H 3.7e-4, NIRCam 4.7e-4, MIRI 2.1e-3, **PRISM 1.0e-2** (21,500 points). The
best-fit Rp/R* from the grid is 0.146 for the others and 0.154 for PRISM.

**Correction (2026-12-07, ADR 0010).** This record named PRISM the suspect for the 10.49.
It is not the cause: with PRISM removed the folded fit still gave 10.97, and each mode alone
gives 11.2 to 11.5. The cause is TransitFit's folded mode, which folds filters that each
saw one visit with a period nothing measured. With `fitting_mode='all'` five modes give
11.42. The same mechanism also explains most of the timing offset below.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| No per-mission timing offset parameter | A single ephemeris is the method; the offset is within what the TESS ephemeris allows; no literature for it | An offset parameter |
| No automatic gate on observation quality | No defensible threshold, no published criterion | A scatter or depth cut |
| Print every JWST observation used, with its scatter | The user can see an outlier such as PRISM | Silence |
| Warn whenever more than one observation is fitted, with or without `jwst_instruments` | The case that gave a wrong answer had no sign. (The wording blamed PRISM's scatter for a biased geometry; ADR 0010 shows it does not bias the geometry, so the warning now speaks of the per-filter depths.) | Warning only when no instrument is given; making `jwst_instruments` required |

## Expected behaviour
Each JWST run prints the observations fitted and their scatter. Combining several
observations adds a warning. Fit results do not change.

## Verification
`test_jwst_modes_are_listed_and_a_mixed_fit_is_warned_about`. Parity ignores the new
lines. The fit with and without PRISM was done (ADR 0010): PRISM is not the cause. A
quality criterion would still need literature first.
