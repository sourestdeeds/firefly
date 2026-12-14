# 0014: HST WFC3 curves in a fit with other missions

- Status: Accepted for the mechanism (the real all-missions run did not converge; see Verification)
- Date: 2026-12-07

## Revision 2026-12-13 (ADR 0032)
HST is now a mission (`mission=['tess', 'jwst', 'hst']`), not an external entry with `systematics: 'wfc3'`. What changed: `FitConfig.has_wfc3` is gone (the LDTk multiplier is 10 whenever `'hst'` is in the missions), and the data ephemeris leaves HST curves out through the mission's `timed = False` and not by matching the model's name. The mechanism, the warning and the verification below are unchanged; the text below describes the earlier route.

## Feature
Let `systematics='wfc3'` curves (ADR 0011) be fitted together with TESS, JWST and other
external curves in one run, so that one call can use every kind of data Firefly reads. This
supersedes the row of ADR 0011 that said an HST fit may include no other data and raised an
error for it. (ADR 0011's text is left as it was and marked superseded.)

## Scientific basis
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139): TransitFit fits several
  instruments in one run; the paper's WASP-96 b section fits JWST and WFC3 together, from a
  different reduction and without the Eq. 29 model (as ADR 0011 said; not re-read here).
- **No published fit of HST, JWST, TESS and ground data in one TransitFit run with a shared
  ephemeris was found**, so this is Firefly's own extension, like the TESS and JWST joint
  mode (ADR 0001). The SPEARNET papers fit the datasets separately and combine the results
  (A-thano et al., arXiv:2604.05907).

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The refusal in `FitConfig` is removed, and `check_wfc3` becomes `has_wfc3`, which only says whether a `wfc3` entry is present | The user asked for one fit with every mission, and the mechanism needs nothing else: `MultiRetrieval.curve_info` already gives each curve the index of its own detrending model, so a fit can hold nth-order curves (TESS, JWST), `off` curves (detrended ground data) and `wfc3` curves, each with its own limits. A real `run_retrieval` with all three (`test_transitfit_fits_wfc3_visits_beside_polynomial_and_detrended_curves`) recovers each filter's depth and gives each visit its own five coefficients | Keeping the refusal |
| The ephemeris is the one every other multi-mission fit uses: P narrowed to the archive's uncertainty (or fixed), t0 moved to the epoch nearest the mean time of all the curves, and the t0 width widened to cover the period error over those epochs | Nothing new is needed to share it, and ADR 0010's `check_fold` reads each filter's own fit against the folded one afterwards. What is new is that HST adds years to the baseline, so **a warning is printed when a `wfc3` curve is in the fit and the period prior lets the furthest curve land more than a quarter of the transit duration from the ephemeris**, with the numbers. It does not stop the fit, **and it is not enough**: it did not fire on the real run that failed (8 minutes of drift against 33, see Verification) | Fitting a t0 per visit (`allow_ttv`, which the ban on `fit_ttv` in multi-mission fits excludes); a hard refusal at some reach |
| `fit_ttv` stays refused with more than one mission | Unchanged (ADR 0009) | |
| `ldtk_uncertainty_multiplier` defaults to 10 for the whole fit whenever a `wfc3` entry is in it, as it already did for JWST | It is one number for the run; the TransitFit paper inflates it for HST and JWST | A per-filter value (not supported by TransitFit) |
| Folded mode follows ADR 0010: it needs a filter with three curves. In a folded fit the detrending is fitted in each filter's own pre-fit and off in the folded fit, so an HST filter with two visits is fitted for its systematics only in its pre-fit | That is how TransitFit's folded route works (ADR 0011) | |

## Expected behaviour
`firefly('hatp26b', mission=['tess', 'jwst', 'external'], external_curves=<ground and wfc3
entries>)` runs. A fit whose period prior lets a visit drift prints the warning with minutes.

## Verification
- **The mechanism works.** A real `run_retrieval` with two WFC3 visits, two nth-order curves and
  one detrended curve in three filters (`test_transitfit_fits_wfc3_visits_beside_polynomial_and_detrended_curves`,
  nlive 300, two processes, 7.5 minutes): each visit got its own five coefficients, the
  polynomial curves two each, the detrended curve none, and each filter's depth was recovered
  within 0.01. Routing a polynomial curve to the HST model makes it fail at once (a time the
  table does not hold).
- **The warning and the config** have unit tests (the warning fires at 43 minutes of drift against
  a 130 minute transit and not at 22). It first fired only with a `wfc3` curve; ADR 0015 made it
  apply to every multi-mission fit.
- **A real all-missions run completes.** HAT-P-26 b, example 08: TESS sector 50 (SPOC 120 s), NIRISS,
  13 SPEARNET ground nights in six filters (every 8th row, placeholder bands) and two WFC3 G141
  visits of programme 14260, 19 curves in 9 filters, folded, nlive 800, 8 processes: **167
  minutes**, no traceback, `fold_alignment.csv` written for all nine filters.
- **Its shared geometry did not converge, and must not be quoted.** The folded joint fit gives
  a/R* 7.08 (+4.3, -0.03), i 81.96 (+5.4, -1.1) (an impact parameter near 1) and P 4.234509 +- 3e-6,
  against the earlier ground-only `all` fit of ADR 0010 (a/R* 12.06 +- 0.73, i 89.5 +- 0.9, P 4.2345012 +- 1.0e-6)
  and the paper's Eq. 3 (P 4.234503 +- 1e-6). Each filter's own pre-fit gives a/R* 9 to 13 (NIRISS
  11.7 +- 0.5, HST 11.1 +- 0.5), and a direct fit of each folded curve (TESS, NIRISS, HST) on its own
  gives 11.6, 11.9 and 12.4 with i 87.0 to 87.7. With each filter's depth free, the joint
  chi-squared of the folded data is 77,574 at the sampler's solution and 30,330 at a/R* 11.6, i 87.0
  (NIRISS 40,669 against 14,465, HST 21,170 against 659).
- **What the misfit is.** A free timing shift per filter on the folded curves (at a/R* 11.6, i 87.0)
  needs, against the joint fit's own P and t0: NIRISS +476 +- 4 s, TESS +285 +- 51 s, HST -90 +- 7 s,
  ground -174 to +215 s (errors 80 to 220 s). Against the mean epoch of each filter these shifts lie on a
  straight line (constant +135 s, slope 0.908 s per epoch, chi-squared 5.9 for 7 degrees of freedom).
  So the joint P and t0 are wrong: P is too long by about 1.05e-5 d (3.5 times its own error), which
  puts the data at P about 4.234499, consistent with the ground-only value at 2.4 sigma and the
  paper's at 4.2 sigma of their 1e-6 errors. **The line is set almost entirely by NIRISS and HST** (the
  other filters' errors are 50 to 220 s), so it cannot show whether one instrument has an offset of
  its own: relative to the line through TESS and HST, NIRISS sits about +114 s, the same sign and
  size as the +134 s NIRISS offset recorded in ADR 0010 and the JWST timing offset of ADR 0005. A
  shared ephemeris cannot absorb such an offset, so two effects are probably present and the data
  cannot separate them. The fitted jitter of NIRISS and HST in the pre-fits is small (2.7e-5 and
  6e-5 to 9e-5), so the sampler did not accept the grazing solution by inflating errors.
- **`check_fold` missed it.** It flagged nothing (largest filter 2.0 sigma in t0, the HST filter)
  because it compares each filter's pre-fit t0 and P with their own errors (NIRISS 141 s), which are
  far looser than what the folded curves constrain (4 s). The drift warning did not fire either
  (8 minutes of drift against a 33 minute threshold). ADR 0015 (version 0.17) addresses both: it
  centres the period on the data and reports that run's late filters. Run B below converged, once. Whether HST, the placeholder ground bands and the 10-fold limb-darkening
  inflation (which applies to every filter once HST is in the fit), or folded mode with nine filters
  contributed was **not tested** (a run without HST takes about as long).
- **Addendum (2026-12-07, review of the ADRs): the folded stage ran in two batches and they disagree.**
  The files of the saved run (`plots/posteriors/folded/batch_*_samples_results_with_asymmetric_errors.csv`)
  give, for batch 0 (TESS, NIRISS and four ground filters), a/R\* 7.06 (+0.05, -0.01), i 80.9, **eccentricity
  0.45 and omega 13 degrees**, and for batch 1 a/R\* 11.14 (+0.69, -0.47), i 87.1, eccentricity 0.11 +- 0.05,
  which agrees with each filter's own fit. The reported joint value is a/R\* 7.08 (-0.03, +4.30) and i 81.96
  (-1.07, +5.42) in the asymmetric-error file, and 7.08 +- 0.04 with eccentricity 0.451 +- 0.002 in
  `Complete_results.csv`. Eccentricity and omega were free (archive priors 0.12 +- 0.06 and 46 +- 23); the paper
  fixes eccentricity to 0 and ADR 0009 blamed free eccentricity for broad geometry on this planet. **How
  TransitFit merges the batches was not read from its source.** The gap is about 8 times the combined error and
  nothing flagged it. The batches fit 22 and 19 free parameters, so an argument that nlive 800 was too low does
  not hold. Which of the free eccentricity, the TESS and NIRISS mis-phasing, the filter pairing or the batching
  caused batch 0's grazing solution is untested (`docs/roadmap.md` 0.1 and 1.1).
- **Run A (2026-12-07): fixing eccentricity at 0 does not fix it.** The same data and settings with eccentricity
  and omega fixed (a pre-written priors file, which the pipeline keeps) and the 0.17 data ephemeris switched off:
  82 minutes, no traceback, and the folded batches still disagree, a/R\* 7.06 (+0.06, -0.05) against 11.93
  (+0.21, -0.23) and i 82.9 against 87.7. Free eccentricity is therefore not the cause (`docs/roadmap.md` 1.1).
- **Run B (2026-12-07): with the data ephemeris and eccentricity fixed, it converges (one run, unseeded sampler).** Run A plus the 0.17 data ephemeris
  (P centred on 4.23450165 +- 2.2e-6 from 8 of 19 curves): 78.6 minutes, no traceback, the folded batches agree
  (a/R\* 12.23 and 12.45, i 87.55 and 87.66) and the joint value is a/R\* 12.29 (+0.26, -0.15), i 87.59 (+0.19, -0.13),
  P 4.234500 +- 7e-6, within about 1 sigma of the paper's 12.51 +- 0.07 and 87.82 +- 0.05. Folded shifts: NIRISS
  -46 +- 4 s, HST -24 +- 7 s.
- **Run C (2026-12-07): the default pipeline (eccentricity free) with the data ephemeris does NOT converge (one run, unseeded
  sampler).** The same data and settings as run B with eccentricity left free, 0.18 code: 160 minutes, no traceback. The
  criteria were written before the run (folded batches agree within 3 sigma; joint a/R\* within 2 sigma of the paper's
  12.51 +- 0.07) and **both fail**. The batches disagree in a/R\* (9.07 and 10.94, 3.9 sigma), inclination (84.43 and 87.02,
  7.6 sigma) and eccentricity (0.50 and 0.18, 10.5 sigma; omega 13 and 35, 1.4 sigma, not flagged). The joint result is
  a/R\* 9.10 +- 0.07, i 84.58 +- 0.08, ecc 0.49 +- 0.01 (the archive prior is 0.12 +- 0.06), P 4.234504 and T0
  2459623.84455 +- 0.00043. Folded shifts: NIRISS -30 +- 4 s (7 sigma), TESS +106 +- 54 s, the 1100-1650 nm HST curves
  +139 +- 7 s. The batch check printed its warning for a, inc and ecc, as designed. **Reading, not proof:** with the same
  period prior as run B, freeing eccentricity moved the answer from the paper's geometry to a degenerate one (a/R\*,
  inclination, eccentricity and omega trade off), so eccentricity is the variable that matters, together with the period.
  One run each (A, B, C) cannot separate this from sampler luck (see the repeats below). **A decision for the project owner**:
  whether multi-mission fits should fix or narrow eccentricity (the prior here is 0.12 +- 0.06 and the posterior sits about 6
  sigma from it).
- **Repeats of B and C (overnight, 2026-12-08; the same data, settings and 0.21.0 code, unseeded sampler, run one at a
  time, `validation/overnight/`).** **B2 (eccentricity fixed) converged again** (76.6 min): the folded batches agree, a/R\*
  12.22 +- 0.14 and i 87.50, NIRISS -62 +- 4 s from the folded ephemeris. **C2 (the default, eccentricity free) failed again**
  (137.6 min): the batches disagree in a/R\* (9.27 and 11.47, 3.2 sigma), inclination (84.71 and 87.26, 6.2 sigma) and
  eccentricity (0.52 and 0.08, 6.1 sigma); joint a/R\* 9.30 +- 0.07, i 84.83 +- 0.08, ecc 0.497 +- 0.012, omega 11.0 +- 1.5.
  **The two C runs land in the same place** (a/R\* 9.10 and 9.30, i 84.58 and 84.83, ecc 0.49 and 0.50, omega 13.5 and 11.0), so
  the failure is a **reproducible degenerate solution, not sampler noise**. The folded-ephemeris shifts of the 1100-1650 nm HST
  curves flip sign between the two settings: -24 and -44 s (3 and 7 sigma) in B and B2, **+139 and +144 s (20 and 19 sigma) in
  both C runs**; NIRISS is -46 and -62 s in B and B2 and -30 and -21 s in the C runs. So even the converged B runs leave
  per-filter shifts of tens of seconds, several sigma from the fold (the `fold_alignment.csv` check reports them); they are
  small beside the C shift. With two runs each, the contrast (eccentricity
  fixed converges, free does not, same data and same period prior) is **repeatable**; it is still one planet, one data set and
  a handful of runs. **Wording corrected:** B and B2 are described elsewhere as 'within about 1 sigma' of the paper; with the
  fit's own symmetric error their a/R\* is 1.5 and 1.9 sigma and their inclination 2.1 and 2.7 sigma from it (the 1 sigma used
  the one-sided error towards the paper). They meet the criterion for a/R\* (within 2 sigma), but only just, and not for the
  inclination. The repeat of A (eccentricity fixed, data ephemeris off) was not run (the budget ran out).
- Not verified: any all-missions result as a measurement; a fit without HST for comparison; a run
  in `all` mode; other planets.

- **Repeat of run A (A2, 2026-12-10; 0.21.0 snapshot, 80.5 min, no traceback): fails again.** Eccentricity
  fixed, data ephemeris off. The folded batches disagree in a/R\* (9.37 and 12.18, 10.9 sigma) and inclination
  (85.34 and 87.66, 10.7 sigma); joint a/R\* 9.75 +- 0.09, 24.6 sigma from the paper; NIRISS is 282 s (39 sigma)
  from the folded ephemeris. The place differs from run A's (7.32) but the verdict is the same. So A fails 2 of
  2, B converges 2 of 2, C fails 2 of 2: **on this planet the fit needs both the data ephemeris and a fixed
  eccentricity.** ADR 0020 makes the second the default.

- **A third run with run B's inputs (2026-12-10; 0.22.0, which sets the same priors itself): fails.** a/R\* 11.77
  +- 0.13, batches 11.60 and 12.24 (2.8 sigma, not flagged). So B's configuration converges in 2 of 3, not always.
- **The source of that scatter: how the filters are folded** (the first description of this, written on
  2026-12-10, was wrong in one respect and is replaced here). TransitFit folds every curve with **one P and one
  t0, each a separate inverse-variance mean over the filters** (`retriever.py`, `_fold_lightcurves`). A single
  visit 119 orbits from the reference time constrains only t0 + 119 P, so the two means can miss its transit.
  Predicted as (t0_NIRISS - t0_fold) + 119 (P_NIRISS - P_fold), against `fold_alignment.csv`:

  | Run | predicted | measured | a/R\* of folded batch 0 |
  |---|---|---|---|
  | B | -47 s | -46 s | 12.23 |
  | B2 | -64 s | -62 s | 12.14 |
  | third | -129 s | -127 s | 11.60 |
  | fourth | -62 s | -63 s | 12.32 |

  Batch 0 holds NIRISS. The fourth run passed (joint a/R\* 12.28), so B's configuration converges in 3 of 4.
  The fix is ADR 0022.

- **Folding test, criteria written before it ran (2026-12-11).** The same fit as the acceptance runs (0.22.0
  snapshot), with one change made by the driver after the ephemeris step: the P prior's width is set to 1e-8 d, so
  every filter's own period equals the folding period. t0 and everything else are untouched. Two runs.
  - The idea is **supported** if the NIRISS shift in `fold_alignment.csv` is within 3 sigma of zero (about 12 s) in
    both runs; it is **wrong** if either run shows 46 s or more, the smallest shift seen without the change.
    Anything between means it is part of the cause.
  - a/R\* is reported against the usual criterion, but two runs cannot show a change of pass rate: without the
    change 3 of 4 already pass.
- **Folding test, result (2026-12-11; two runs, 76 and 81 min, no traceback): supported.**

  | Run | NIRISS shift | joint a/R\* (paper 12.51 +- 0.07) | joint i (paper 87.82 +- 0.05) | 1100-1650 nm shift |
  |---|---|---|---|---|
  | pinned 1 | -0.4 +- 3.9 s | 12.56 +- 0.14 (0.3 sigma) | 87.86 +- 0.11 (0.4 sigma) | +50 +- 6 s |
  | pinned 2 | -2.5 +- 3.9 s | 12.53 +- 0.14 (0.1 sigma) | 87.82 +- 0.11 (0.0 sigma) | +50 +- 7 s |

  Both NIRISS shifts are within 3 sigma of zero, against 46 to 127 s without the change, so **the NIRISS offset
  comes from the folding ephemeris**. Both runs also pass the
  convergence criteria and are closer to the paper than any earlier run (a/R\* 11.77 to 12.29, i 87.21 to
  87.59). Two runs on one planet. **Not explained:** the HST filter is +50 s in both, so something else shifts
  it. **This is a diagnostic, not a fix:** pinning P makes the reported period error meaningless (3e-9 d); a fix
  has to fold consistently and still report an honest P.
