**Superseded on 2026-12-07 by `docs/roadmap.md`** (written after the ADR review in `docs/review-2026-12-07.md`). Its open items are carried there: TTV statistics and orbital decay as 2.1, `error_scaling` for the TESS path as 2.5; the JWST quality gate is dropped. Kept for the evidence it holds.

# Future work

Planned 2026-12-06, after PR #18 (the object-oriented rewrite and the fixes found with
it). Each item needs an ADR in `docs/adr/` before code (see CLAUDE.md), with papers
checked against the arXiv API. TransitFit's own new options are described in
`docs/transitfit-4-review.md`; the evidence for items 1 to 5 comes from ADRs 0002 to
0006 and the WASP-43 b report.

Order is by value for the effort. Nothing here has been started. The sequence of pull
requests, including HST and SPEARNET data, is in `docs/roadmap-2026-12-06.md`.

## 1. Seed the curve sampling (done: #20, ADR 0007)
- **Why:** `CurveSet.sample` and `sample_each_filter` use Python's `random` with no seed,
  so two runs fit different curves. The WASP-43 b comparisons in
  `docs/wasp43b-report.md` cannot be repeated, and the old report's "seed 43" is not in
  the code (it was in a driver).
- **What:** a `seed` argument on `firefly()` and `FitConfig`, recorded in `variables.txt`.
- **Limit:** TransitFit 4.3.0's `run_retrieval` has no seed or `rstate` argument (searched
  its source), so the nested sampling itself stays unseeded. Say so; do not claim
  reproducible fits.
- **Check:** a test that two runs with one seed choose the same curves.
- **Papers:** none needed.

## 2. TTV statistics
- **Why:** the docstring pass and the WASP-43 b TTV run found that the TTV summary is weak.
  - `oc_fold` never uses `t0err`.
  - O-C is measured against the archive t0 with a fixed P, not a fitted linear
    ephemeris, so an ephemeris error looks like a trend.
  - `mean_avg_err` is the mean absolute difference between the O-C values and their
    errors, which has no clear meaning.
  - The short-term periodogram has an empty frequency grid for curves spread over years
    (the WASP-43 b run), and its failure was silent until ADR 0002.
- **What:** fit a linear ephemeris to the per-epoch times and report chi-squared, BIC
  and the slope with its error, as A-thano et al. do (AJ 166, 2023,
  doi 10.3847/1538-3881/acfeea = arXiv:2303.03610; arXiv:2604.05907). Re-read their
  method sections first: only the abstract and some tables of the second were read.
- **Papers still to find:** a Lomb-Scargle reference for the periodogram (check the id
  before citing). A worked example of comparing a constant period, a period decay and a
  sinusoid with the BIC is Yang et al., arXiv:2409.07865 (K2-237 b; method read
  2026-12-07, not TransitFit).
- **Check:** reproduce the linear-fit statistics of a planet from those papers from its
  published mid-times, then run the pipeline on the same planet.

## 3. Orbital decay (`fit_ttv_taylor`)
- **Why:** the WASP-43 b paper tests for decay (dP/dE = -3 +1/-1 x 10^-11 d per orbit, no
  strong evidence); Firefly's TTV mode cannot. TransitFit 4.3.0 has the mode.
- **What:** an option that sets `fit_ttv_taylor` and the `p_prime` and `p_dprime`
  priors, and reports them.
- **Papers:** arXiv:2604.05907 for the test. No methods paper describes the TransitFit
  feature: cite the code and commit and say so.
- **Check:** `inject_ttv_signal.py` (in TransitFit) builds light curves with a known TTV
  signal, for a test that recovers it. Then WASP-43 b with most of the transits, not 14;
  that is a long run, so budget for it.
- **Depends on:** items 1 and 2.

## 4. Asymmetric errors in the summary tables (done: #20, ADR 0008)
- **Why:** TransitFit 4.3.0 writes `results_with_asymmetric_errors.csv` in folded mode;
  Firefly reads only the symmetric error. a/R* and i are skewed.
- **What:** add the lower and upper errors to the summary row, keeping the symmetric
  ones. Small.
- **Check:** a test against a synthetic results file; one real run.

## 5. The JWST all-instrument question (answered; a quality gate is still open)
- **Answer (ADR 0010):** the wrong a/R* (10.49 for every WASP-39 b mode) was TransitFit's folded
  mode folding one-visit filters with an unmeasured period. PRISM is not the cause: each
  mode alone gives a/R* 11.2 to 11.5 and five modes in `all` mode give 11.42. Firefly now
  uses `all` there and checks every folded run.
- **Answered:** with PRISM (scatter 1e-2 against 2e-4) in the fit and `all` mode, the geometry
  is unaffected (a/R* 11.416 ± 0.016, i 87.76). **Still open:** PRISM's own Rp/R\* is 0.130
  against 0.144 to 0.146 for the other modes, which questions its white-light product, and
  whether any quality gate is justified. A gate needs literature first (arXiv:2211.10493, 2211.10487, 2211.10489, 2211.10488, whose text was
  truncated when read).
- **Also:** a per-detector bandpass would let NIRSpec G395H use NRS2 (NRS1 is unusable
  for the programmes tried).
- **Also:** a data-driven initial ephemeris (per-curve mid-times, then a linear fit) would
  replace archive periods such as NASA's for WASP-39 b, which is 4 sigma off its own error.
  Needs an ADR.

## 6. `error_scaling` for the TESS path
- **Why:** the remaining known TESS problem. The TESS path adds no jitter term and its
  errors come from the pipeline.
- **What:** use TransitFit's error scaling for TESS; read what Hayes et al.
  (arXiv:2103.12139) say about rescaling errors, and test on WASP-39 b, where the
  baselines are known.
- **Check:** the WASP-39 b TESS result must stay inside the old errors, and the
  folded residuals should be no worse.

## 7. Lower priority
- `weighted_uncertainties`: test what it does to a batched TESS fit before choosing a
  default.
- UltraNest as an optional cross-check sampler (not a dependency today).
- Python 3.12 and later: `batman` imports `distutils`, so `setuptools` is needed. Untested.
- The `kep` archive is downloaded and not read.
- WASP-43 b: the report and README numbers are from TransitFit 3.4.1 apart from the
  TTV run; rerun the three modes on 4.3.0.

## Checked and left alone: splitting the light curves
Firefly splits each sector with TransitFit's `split_lightcurve_file` (through
`CurveSet.split`); it has no splitter of its own. Checked 2026-12-06:
- **Speed:** 40 ms for a 27-day sector, 0.6 s for 90,000 points. A vectorised version gave
  identical curves in 2 to 18 ms, which is not worth a change when a fit takes tens of
  minutes.
- **Ephemeris error:** a synthetic planet kept every transit with the predicted
  mid-time off by up to 2 h, because the window is wide (6 transit durations each
  side) and the cutoff only asks for data near the predicted centre.
- **Real data (WASP-43 b, 5 sectors, 138 curves):** every curve has at least 33 points
  before and 37 after the transit, and at least 2.5 h of baseline each side; one curve
  has under half of the in-transit points; 7 empty periods were discarded.
- **Known gap:** the cutoff does not require baseline on both sides, so a transit at the
  start or end of a data stretch is accepted (3 of 33 in a synthetic test with such
  gaps; none in the real data). If a planet shows this, add a Firefly-side check on
  the baseline each side, with an ADR.

## For the project owner
- Licence: `LICENSE` is GPL v3 and the package metadata was MIT until PR #18 changed it
  to GPL-3.0. Revert the two metadata lines if MIT was meant, and then change `LICENSE`.
- Whether to ask the TransitFit authors for a reference for the changes since 3.4.1.
