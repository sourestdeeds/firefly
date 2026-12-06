# 0004: Centre the TESS ephemeris priors on the data

- Status: Accepted
- Date: 2026-12-06

## Feature
`mission='tess'` fitted WASP-43 b to nonsense on TransitFit 4.3.0, in both the
pre-rewrite and the rewritten code: P 0.81426 and 0.81411 d against 0.81347, with
transits scattered over all phases. The TESS path gave TransitFit a P prior with
sigma = P x 1e-3 (8e-4 d) and a t0 prior (sigma 0.007 d) at the archive epoch, which
for WASP-43 b is about 3,000 orbits before the data. One sigma of P is then a shift of
days at the data, so the sampler can settle on any phase. The multi-mission path
already moves t0 to the data and narrows P. This gives the TESS path the same step.

## Scientific basis
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139) (SPEARNET), the
  TransitFit paper: in the WASP-127 b analysis t0 is shifted to the span of the data
  "to reduce extrapolation", and P is fixed only in the TTV workflow. Read in full
  earlier; the wording is from `docs/jwst-fitting-research.md`, which marks
  re-centring as supported.
- No published source was found for narrowing P to the archive uncertainty: that is a
  Firefly choice, made in the multi-mission path and extended here.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| One shared `Retrieval.centre_ephemeris`, used by both pipelines | One definition of the step; the multi-mission output must not change | A second copy in `TessRetrieval` |
| Move t0 to the epoch nearest the mean time of the curves; set P sigma to the archive uncertainty, or fix P if none | As in the multi-mission path | Only moving t0, which leaves a P error of 8e-4 d x the baseline |
| P width comes from the NASA table's `pl_orbpererr1` even when `archive='eu'` | Both pipelines then behave the same | A width per archive |
| Skip the step for `fit_ttv` | P is already fixed at the SPEARNET value, and the O-C is computed against the archive t0, so moving t0 would shift every O-C by N x P | Applying it everywhere |
| Skip the step when `auto=False` | The user has edited the priors and they must not be overwritten | Overwriting |

## Expected behaviour
TESS-only fits print the same two lines the multi-mission path prints (the t0 move
and the P constraint). The priors file has t0 on the data and a narrow P. TTV fits and
`auto=False` runs are unchanged. A planet whose archive period is poorly known now gets
a narrow P prior from that archive, so a wrong archive period cannot be corrected
by the data as easily (the multi-mission path has the same limit).

## Verification
Tests: t0 lands on the data and P is narrowed; TTV and hand-edited priors are
untouched. The multi-mission parity cases are unchanged; the TESS parity cases run
with this step switched off in the driver (the fake TransitFit echoes the priors), so
the rest of the pipeline is still compared.

Real fits, TransitFit 4.3.0 at `6bb8ce9`, nlive=800, no traceback, folded panels centred at
phase 0 with flat residuals (a single run each, with unseeded sampling):
- WASP-43 b, `mission='tess'`, 14 of 138 curves, run twice (different curves). Before:
  failed in both the old and the rewritten code. After:
  a/R* 4.87 ± 0.07 and 4.82 ± 0.06, i 82.22 ± 0.27 and 82.02 ± 0.24, Rp/R* 0.1573
  and 0.1586, against the paper's TESS values of 4.83 ± 0.02 and 82.03 ± 0.06
  (arXiv:2604.05907, read through a summarising tool). P is 0.813474 but, with its
  prior narrowed to 1e-6 d, that is the prior and not a measurement.
- WASP-39 b, `mission='tess'`, all curves: a/R* 11.54 ± 0.31, i 87.93 ± 0.35,
  Rp/R* 0.1418 ± 0.0011, against 11.49, 87.86, 0.1418 before this change.

Not checked: planets whose archive period is wrong by more than its stated uncertainty.
The narrow P prior would then fight the data; a fit that finds P pinned at the edge of
its prior is the sign.
