# 0022: Fold with a period and t0 that were combined together

- Status: Accepted (2026-12-11: the project owner chose option A, in a fork of TransitFit). Acceptance criteria 1 to 4 met; 5 met for TESS and **not met for WASP-43 b HST**, whose a/R\* moved toward the published value for a reason not yet found
- Date: 2026-12-11

## Feature
In folded mode TransitFit first fits each filter alone, then folds every curve with one P and t0. It makes
those by taking the **inverse-variance mean of P over the filters, and separately of t0**
(`retriever.py`, `_fold_lightcurves`, the same at upstream commit 6bb8ce9, which is our pin). A filter with one
or two visits far from the reference time measures neither P nor t0 well, only the combination t0 + N P, very
well. Averaging the two separately throws that away, so the folded ephemeris can miss a precisely timed
transit by minutes. On HAT-P-26 b all missions it misses NIRISS (timed to 4 s) by 46 to 127 s, differently in
every run, and that moves a/R\* from 12.3 to 11.8 (ADR 0014). ADR 0010 recorded the same symptom (NIRISS about
130 s out in joint fits) without the cause.

**Evidence that this is the cause** (six saved runs): the folding P and t0 printed in each log equal the
weighted means of the filters' summaries, and the NIRISS offset predicted as
(t0_NIRISS - t0_fold) + 119 (P_NIRISS - P_fold) is -47, -64, -129, -62, -1 and -1 s against -46, -62, -127, -63,
-0.4 and -2.5 s measured. The last two runs had P pinned.

## Scientific basis
- Hayes et al. 2021, the TransitFit paper (arXiv:2103.12139), raw text read 2026-12-11: Sec. 2.4 ends by saying
  the batch results are combined as "a weighted mean of all parameters"; Sec. 2.5 describes the two-step folded
  retrieval and does not say how P and t0 are combined for the fold.
- The proposed combination is Bayes' rule for Gaussian posteriors that share a prior (add the inverse
  covariances, count the prior once). **No paper was read for it.**

## Offline test of the proposal (done, before any code)
The saved sampler results of the four unpinned runs, combining each filter's 2 x 2 covariance of (P, t0)
(`~/DEV/firefly-runs/folding_2026-12-11/joint_ephemeris.py`; the same with the fork's code: `lib_check.py`,
`bench_check.py` and their `.out` files there):

| Run | NIRISS offset today | with the joint combination | joint P (d) |
|---|---|---|---|
| B | -46 s | -0.2 s | 4.23449978 +- 8.7e-7 |
| B2 | -62 s | -0.3 s | 4.23449973 +- 8.7e-7 |
| acceptance 1 | -127 s | -0.3 s | 4.23449978 +- 8.6e-7 |
| acceptance 2 | -63 s | -0.2 s | 4.23449963 +- 8.7e-7 |

P agrees between runs to 1.5e-7 d (the separate means differ by 2.5e-6), and is 2.4 sigma from the paper's
4.234503 +- 1e-6 (register `a26_eq3_P`). This shows where the curves would be placed; **no fit has been run with
it.**

## Options
| | NIRISS offset | Reported P error | Where |
|---|---|---|---|
| **A. Joint combination** (recommended) | removed (offline) | honest, from the covariance | TransitFit |
| B. Fold each filter with its own (t0, P) | removed by construction | needs a separate combination anyway | TransitFit |
| C. Pin P from Firefly's data ephemeris | removed (two real runs, a/R\* 12.56 and 12.53) | **meaningless (3e-9 d)**, and the curves count twice (ADR 0015) | Firefly only |

Rejected: replacing TransitFit's private method from Firefly at run time (it would break silently when the
pin moves).

For A or B the code is TransitFit's: either a pull request upstream, then move the pin ("Updating
TransitFit" in `CLAUDE.md`), or pin a fork until upstream takes it.

## Acceptance test (written before the work)
On the HAT-P-26 b all-missions fit with default priors, at least two runs:
1. The NIRISS offset is within 3 sigma of zero in every run.
2. The reported P has an error above 1e-7 d and lies within 3 sigma of 4.234503 +- 1e-6.
3. The folded batches agree within 3 sigma and a/R\* is within 2 sigma of 12.51 +- 0.07 in every run.
4. WASP-39 b joint (no known timing variations; NIRISS is 17 +- 2 s today): the NIRISS offset does not grow.
5. WASP-39 b TESS and WASP-43 b HST stay within the run-to-run scatter measured on 2026-12-11.

Wrong if 1 fails: then the separate means are not the cause, or the Gaussian approximation is too poor.

## Decisions
- **Option A, made in a fork of TransitFit** (the owner, 2026-12-11), to be offered upstream as a pull request if
  the owner agrees. SPEARNET/TransitFit has issues switched off, so it cannot be reported as an issue.
- The combination is `combine_ephemeris` (`transitfit/_utils.py`). `Complete_results.csv` reports the same P and
  t0, which before it averaged separately a second time.
- TTV fits, a fixed P or t0, a prior that is neither uniform nor Gaussian, or any failure keep the old method;
  the log says which ran.

## Expected behaviour
A folded multi-filter run places every filter's transit where that filter measured it, as far as one linear
ephemeris can.

## Verification
Code: the fork's tests (`tests/test_joint_ephemeris.py`: exact Gaussian cases, one bounded real folded run repeated
20 times without a failure, 8 deliberate breakages all caught). Real fits, 2026-12-11, nine of them with the fork's
commit `2f38e2f` and Firefly 0.22.0, one at a time, no traceback, every log saying "combined jointly" and none
"averaged separately" (`~/DEV/firefly-runs/folding_fix/`; the scripts that read them are beside the earlier checks in
`~/DEV/firefly-runs/folding_2026-12-11/`). These are regression and consistency checks against our own earlier runs
and against published numbers, as stated per row.

| Acceptance criterion | Result |
|---|---|
| 1. NIRISS offset within 3 sigma of zero, every run | **Met**: HAT-P-26 b -0.7 +- 3.7 s in both runs (was -46 to -127 s) |
| 2. P error above 1e-7 d and within 3 sigma of the paper | **Met, narrowly**: error 8.7e-7 and 8.8e-7 d; P is 2.5 and 2.4 sigma from 4.234503 +- 1e-6 |
| 3. Batches agree and a/R\* within 2 sigma, every run | **Met**: batch gaps 0.9 and 0.8 sigma; a/R\* 12.459 +- 0.135 and 12.455 +- 0.137 (0.3 and 0.4 sigma from 12.51); i 87.70 and 87.71 (1.0 and 0.9 sigma from 87.82) |
| 4. WASP-39 b joint: NIRISS offset does not grow | **Met**: 0.5 +- 1.7 s (was 17 +- 2 s); a/R\* 11.453 +- 0.032, i 87.783 +- 0.039 |
| 5. WASP-39 b TESS and WASP-43 b HST stay within the run-to-run scatter of 2026-12-11 | **Met for TESS, not met for HST** (below) |

![The JWST offset in each run](../images/folding_jwst_offset.webp)
![The shared geometry in each run](../images/folding_geometry.webp)
![The JWST transit at ingress and egress](../images/folding_jwst_transit.webp)

**HAT-P-26 b**: the two fixed runs agree with each other (a/R\* 12.459 and 12.455) where four earlier identical
runs gave 11.77 to 12.29. The unexplained +50 s of the 1100-1650 nm filter in the pinned test is gone (-10 and -7 s).

**WASP-39 b TESS** (a folded fit of one filter in two batches; four new runs against the four of the variance
study; none of these has a sampler seed): a/R\* 11.441 against 11.466 (run-to-run scatter 0.067), i 87.81 against
87.85, Rp/R\* 0.14201 against 0.14189. Scatter over the reported error: P 0.45 (was 0.87), a/R\* 0.17 (0.23), i 0.17
(0.21), Rp/R\* 0.25 (0.45). The P error is unchanged at 1.2e-6 d. The effect on the default TESS path is therefore small.

**WASP-43 b HST** (one filter, three visits, two new runs against four): P 0.8134751 +- 9.5e-7 (was 0.8134752 +-
5.6e-7), scatter over error 0.15 (was 0.58). **a/R\* moved from 4.504 to 4.686 and i from 80.95 to 81.53, about 3.4 and
3.2 times the old run-to-run scatter, so the criterion "stay within it" is not met.** Both moved toward the
published values (a/R\* 4.896 and 4.951, i 82.35 and 82.44), from about 7 sigma below to about 3.5, but the register
notes that the published HST row is a different reduction from ours, so closer is not proof it is right.
![WASP-43 b a/R\* in each run](../images/folding_wasp43_hst.webp)
**The cause is not explained.** Sliding the folded model along each visit separately (`per_visit.py`) shows the three
visits were already aligned before the fix (-8 to -17 s, spread 3 to 6 s) and are slightly better after (-2 to -10 s,
spread 7 s), so this is not the large per-visit misalignment found on HAT-P-26 b. A plausible link is the
residual -13 s against -5 s offset acting through the fixed t0 of the folded stage; that was not tested.

- Firefly's `check_fold` against the joint values: one weak filter above 3 sigma in one of four saved HAT-P-26 b runs
  (offline).
- Not tested: any planet with real timing variations beyond HAT-P-26 b, an eccentric planet, fits with fewer than
  three batches per filter.

## What would make this wrong
- A planet with real timing variations: one linear ephemeris cannot put every filter at zero. HAT-P-26 b may
  have them. A would then leave offsets that are real; B would absorb them silently.
- A filter whose (P, t0) posterior is far from Gaussian or has several peaks.
- Batches within a filter can share curves (overlap), which are then counted twice. The old method did the same.
- The 1100-1650 nm offset is **not explained**: its measured transit time moves by about 70 s between runs of
  the same data, ten times its stated error, while NIRISS's moves by 0.5 s. Its curves have two batches, which
  are themselves combined by separate means, and its systematics model takes t0 and P; neither was tested.
