# 0015: A data-driven ephemeris, and the checks that depend on it

- Status: Accepted (two real fits with the new priors; the default all-missions fit that motivated it, eccentricity free, has not been rerun)
- Date: 2026-12-07

## Feature
Every fit took its period and t0 priors from an archive. The data only moved t0 to the epoch
nearest the data and let P keep the archive's uncertainty (`Retrieval.centre_ephemeris`, ADR
0004, used by the TESS and the multi-mission paths alike). An archive period that is stale, has
an error that is too small, or comes from an outlying source (the NASA period of WASP-39 b is
4 sigma from the other values, CLAUDE.md) puts the priors away from the data, and nothing in
the fit said so. The real all-missions fit of HAT-P-26 b (ADR 0014) started from an archive
period that is 1.4 sigma from the one its own curves give, ended with a period about 1e-5 d
from theirs, folded curves several hundred seconds out of phase and a grazing
geometry, and `check_fold` said everything was fine. This builds an ephemeris from the curves
themselves and uses it for:

1. the centre of the P and t0 priors, in both pipelines (TESS only and multi-mission);
2. a period prior that is centred on what the data show and wide enough not to exclude it;
3. the period-drift warning, for every multi-mission fit and not only fits with HST (ADR 0014);
4. `check_fold` (ADR 0010), which now also asks the folded curves for their timing;
5. a record of why the folding rule of ADR 0010 stays as it is (it was to be replaced).

(An earlier list said the TESS path still used the loose period prior: that was wrong. The TESS
path calls the same `centre_ephemeris`; only `fit_ttv`, `auto=False` and edited priors skip it.)

## Scientific basis
- A-thano et al., [arXiv:2604.05907](https://arxiv.org/abs/2604.05907) (WASP-43 b) and
  [arXiv:2303.03610](https://arxiv.org/abs/2303.03610) (HAT-P-26 b): each fits a mid-time per
  transit with TransitFit and takes a linear ephemeris (their Eq. 3) from the times by a linear
  fit. That is the method here, with the per-curve times from a fixed-shape fit. Their values are
  in `tests/test_real_data.py` (read from the papers). **Their linear-fit details (weights,
  outlier handling) were not re-read for this ADR.**
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139): t0 shifted to the span of
  the data. Already used (ADR 0004).
- Winn et al., [arXiv:0804.4475](https://arxiv.org/abs/0804.4475) is the reference for beta in
  the error (ADR 0013; raw text read 2026-12-07: Eq. 2, a median over 15 to 30 minute bins where we use one
  bin of 10).
- The mid-time of a symmetric transit is insensitive to errors in its shape: to first order they
  do not move it. **This is a property of symmetric profiles. It is tested here on real curves
  (the period from the archive's own shape and from a better one agree within one sigma on
  WASP-43 b and HAT-P-26 b), not taken from a paper.**

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **A mid-time per usable curve.** A usable curve has at least 30 points, at least 10 in the transit and at least 5 before ingress and 5 after egress (around the archive's predicted centre, for the archive's t14), and is not a `wfc3` curve (its ramps bias a time). A coarse scan of the mid-time (50 steps either side over one transit duration) with a fixed batman shape (archive rp, a/R*, inclination, generic quadratic limb darkening) times a straight baseline, then a quadratic through the chi-squared at the best step for the time and its error. The shape removes at least 25 from the chi-squared of a flat baseline (5 sigma) or the curve has no transit. The error is scaled by the largest of 1, the square root of the reduced chi-squared and beta (red noise, binned to 10 minutes, ADR 0013) | Cheap (milliseconds a curve), no TransitFit run, a number a person can check. The scan is needed because chi-squared is flat away from the transit. A flat curve was found to be accepted without the detection rule. The curves were cut with the archive ephemeris, so this works only if the archive error is below the cut window; a curve whose transit is not inside the scan is named and dropped | A TransitFit pre-fit per curve (minutes each) |
| **A weighted linear fit of the times against the epoch** (rounded from the archive ephemeris) gives T0 at a reference epoch, P and their errors, scaled by the square root of the reduced chi-squared above 1. The reference epoch is the weighted mean epoch, so T0 and P are uncorrelated. Curves far from a robust line (Theil-Sen: the median slope between pairs of epochs) are dropped one at a time, up to a third of them, while at least 3 distinct epochs remain: a curve is far if its residual is over 4 times the larger of its error and the robust scatter of the residuals (1.4826 x the median absolute residual). Any residual of half the transit duration or more refuses the fit | A weighted fit pulled towards one bad curve and a clipping on its own residuals did not drop a single outlier whose error was small (found on a synthetic case); the robust line does. The half-duration check does not rely on the archive's error (which this ADR distrusts) to know the epoch rounding was right | The archive error x epochs < P/2; one round at 4 MAD around the weighted fit |
| **The data supply the centre and a wider width, and only when they are better.** If the fit is ok, and its period error is below the width of the archive's period prior (or the archive gave no error), P is Gaussian at the data's value with sigma 5 x its error (at least 1e-7 d) and t0 is Gaussian at T0 with sigma 5 x its error (at least 1e-4 d). Otherwise the archive priors stay, with a message. The curves used are those the fit will use (after `curve_sample`) | A prior set to the data error would count the same timings twice and shrink the posterior to about 1/sqrt(2) of what they support. Five sigma cannot exclude the answer, and data that cannot measure the period must not replace a better archive value | Gaussian at the data error; always using the data |
| **A disagreement is reported whichever is used**: a period more than 3 sigma from the archive's, with both errors combined, prints the gap in days and in sigma. If the data are then no better than the archive, its prior is kept but **widened about its centre to half the gap** (and the t0 width grows to cover that over the epochs moved), so the data's value is within about 2 sigma and not excluded by hundreds | An archive that is wrong should be seen to be wrong, and a prior that excludes the answer helps no one. A test with an archive error of 1e-9 against data 8.5e-7 away found the prior kept unchanged before this | Silence; keeping the narrow prior |
| **`data_ephemeris=True` is an argument of `firefly()`**; False gives the archive's priors as before. `fit_ttv`, `auto=False` and edited priors skip the step as they already did | The archive path stays available, the parity tests compare it with the old code (they pass False; the data path has tests of its own), and the choice is recorded in `variables.txt` | No switch |
| **The drift warning applies to every multi-mission fit** (not TESS only), with the period width in effect (the data's if they were used). The quarter-transit threshold of ADR 0014 stays | The reason (curves years apart and a period prior that lets them land at the wrong phase) does not depend on HST | Keeping it HST-only |
| **The folding rule is not changed.** The quantity proposed (a filter's period uncertainty times its largest epoch distance from the fold reference, over the timing error of its curves, folded if at most 3) was computed on the four recorded cases. It sends run 08 to `all` (largest ratio 5.5 with the archive prior and 4.0 with the data's; NIRISS 3.2 and 2.3) and keeps the TESS + NIRISS joint fit (0.3), the 13 ground nights (1.4) and **the two JWST visits** (0.42 and 0.35) folded, where the count rule, and the recorded 200 s misalignment, say `all` | A single-curve filter is degenerate in P and t0 in its own pre-fit, which a prior width times an epoch distance does not capture. The ADR said to keep the count rule if the quantity could not reproduce the verdicts | Adopting the quantity |
| **`check_fold` also asks the folded curves.** `folded_shifts` slides the folded model of the run (its shared P, a/R*, inclination, and each filter's limb darkening) in time along each filter's folded, detrended curves with the depth free, by least squares, with the error scaled by the square root of the reduced chi-squared above 1. A filter is reported if it is more than 3 sigma **and** 60 s from the model. The shifts are written to `fold_alignment.csv` and the advice to fit with `fitting_mode='all'` is as before. It never reruns anything | The old check compared each filter's pre-fit with its own errors, which for a filter with one visit are loose (NIRISS 141 s), so it missed a gap that the folded curve fixes to 4 s. The 60 s floor is chosen so that the NIRISS offset of the recorded WASP-39 b joint fit (+17 +- 2 s, 10 sigma) is not reported: it is **a choice from that one case, not derived** | An automatic rerun in `all` mode (hours, and it hides the fold's failure) |

## Expected behaviour
`Data ephemeris from N of M curves: P = ... +- ... d, T0 = ... +- ... (archive P = ...)` is
printed, then `Centred the priors on the data` or why not. With fewer than 3 distinct epochs
timed it says `No data ephemeris (...)` and the archive priors are used as before.
`fold_alignment.csv` has `shift_s`, `shift_err_s` and `shift_sigma` for each filter, and a filter
more than 3 sigma and 60 s from the folded model is warned about.

## Verification
- **Real curves, from the archive's own starting values and the shape the pipeline builds from
  its priors** (`tests/test_ephemeris.py`, 24 tests). WASP-43 b TESS, 4 curves: each mid-time is
  within 20 s of the one TransitFit fitted (errors about 20 s), and P = 0.81347415 +- 1.1e-7
  against the paper's 0.81347406 +- 1e-8 (0.8 sigma). The input curves of the failed HAT-P-26 b run
  (split and normalised, HST visits left out; 8 of the 17 others can be timed): P = 4.2345016 +-
  2.2e-6, against the ground-only fit of ADR 0010 (4.2345012 +- 1.0e-6), the paper's Eq. 3
  (4.234503 +- 1e-6) and the archive's 4.23452 +- 1.5e-5 (1.2 sigma away); NIRISS timed to 48 s.
  Two WASP-39 b JWST visits are too few (2 epochs) and give the archive values. The archive shape
  and a better one give periods within one sigma on both planets.
- **Synthetic curves** with a known period: recovered from an archive period 1e-4 d off; transits
  moved out of the scan are named and give no ephemeris; a flat curve is not timed; one far curve is
  dropped and named; wrongly rounded epochs are refused; scatter beyond the errors widens the
  period error by about its factor. Breaking each rule (detection, scan edge, error scaling,
  half-duration check, clipping, coverage, minimum epochs, the linear-fit scaling) failed a test.
- **In the pipeline** (`centre_ephemeris`): the HAT-P-26 b priors are centred on the data (P sigma
  1.1e-5, t0 on a data transit time, not 760 epochs earlier); an archive period 6 sigma wrong is
  reported and replaced; four TESS curves narrow the WASP-43 b prior below the archive's; an archive
  error far smaller than the data's is kept; too few curves say why; switching it off keeps the
  archive priors; WFC3 curves are not timed.
- **`check_fold`** (`tests/test_fold_shifts.py`, 5 tests): on the folded fit of the failed run, NIRISS is
  -196 +- 32 s, HST -323 +- 17 s and the g filter +436 +- 105 s from the folded model and are reported;
  on the WASP-39 b joint fit NIRISS is 17 +- 2 s and is not. Breaking the floor, the threshold, the
  sign, the warning or the written columns failed a test.
- **Parity:** 54 pass with `data_ephemeris=False`.
- **A real TESS-only fit with the new priors**, WASP-39 b (the case this was written for: NASA's period
  is the outlier among the sources, CLAUDE.md), default settings, nlive 800, 8 processes, 49.7 minutes, no
  traceback, the folded panel centred at phase 0 with no structure in the residuals. The data
  ephemeris from 7 of 8 curves (sectors 51 and 91, three years apart) is P = 4.05527893 +- 2.6e-6, which is
  **3.5 sigma from the archive's 4.0552941 +- 3.4e-6** and was warned about. It is 0.6 sigma from
  Maciejewski et al. 2016 (4.0552765 +- 3.5e-6) and 1.2 sigma from Carter et al. 2024 (4.0552842 +- 3.5e-6);
  both are in `docs/jwst-fitting-research.md`. The priors were centred on it (P sigma 1.3e-5, t0 sigma
  1.7e-3). The fit gives P = 4.0552789 +- 1.7e-6 (inside the prior, an error of the order of the data's),
  a/R* 11.47 (+0.34, -0.25), i 87.83 (+0.36, -0.24), Rp/R* 0.1420 (+0.0008, -0.0011), against the earlier
  archive-prior TESS run (11.38, 87.76, 0.1429, P 4.055277) and the sourced a/R* about 11.4 to 11.5, i 87.75
  to 87.83 and Rp/R* 0.1446 to 0.1457 of other bands. That agreement shows the new priors do no harm; it
  does not show they fix anything, since the archive priors had also converged for this planet.
- **The all-missions fit that motivated it, rerun twice with eccentricity fixed at 0 (2026-12-07; one run each, nested
  sampling unseeded; placeholder ground bands, every 8th row of the SPEARNET table).** Without the data ephemeris
  (run A) the folded batches still disagree (a/R\* 7.06 against 11.93, 20 sigma); with it (run B, P centred on
  4.23450165 +- 2.2e-6 from 8 of 19 curves) they agree (12.23 and 12.45) and the joint value is a/R\* 12.29 (+0.26,
  -0.15), i 87.59 (+0.19, -0.13), within about 1 sigma of the paper's 12.51 +- 0.07 and 87.82 +- 0.05. This is
  consistent with the period prior having caused the failure, not proof: the run-to-run scatter is unknown, so
  run A is to be repeated after run C.
- **Run C (default pipeline, eccentricity free, data ephemeris on): did not converge** (batches 9.07 and 10.94 in a/R\*, joint
  9.10 against the paper's 12.51; ADR 0014). So the data ephemeris is **not sufficient** for the default pipeline on this fit,
  and the statement above that the period prior is consistent with having caused the failure holds only with eccentricity fixed. A repeat of C failed in the same place (a/R\* 9.30, ecc 0.50) and a repeat of B converged again (ADR 0014).
- **Not verified:** a repeat of A (the data ephemeris off); other planets,
  and the SPEARNET HAT-P-26 b curves at full resolution; the detection rule uses the curves' own errors, so red
  noise or underestimated errors raise it. Every TESS-only fit's P and t0 priors now change by default
  (`spear.csv` rows from before are not comparable); `data_ephemeris=False` restores the archive's.
