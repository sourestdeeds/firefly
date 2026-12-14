# JWST and joint TESS+JWST fitting: literature check and next steps

This document records how the JWST support in Firefly (`mission='jwst'` and
`mission=['tess', 'jwst']`) was checked against the literature, what that check did
and did not establish, and what would improve it. It is meant to be read alongside
the `# JWST` section of the README.

**Summary.** Most of the method follows practice published for TransitFit and for
JWST white-light fits. Two things do not. Fitting TESS and JWST in a single TransitFit
run is a Firefly extension with no published precedent that we could find, and the
error treatment is simpler than the published analyses, so the fit uncertainties are
too small to quote. The three modes agree with each other and with published
WASP-39 b parameters, which shows they are consistent. It does not validate the
method. The JWST mode is suitable for checking geometry, ephemerides and broadband
depths. It is not suitable for precision depths or transmission spectra.

## How the check was done

Three research agents ran in parallel and read sources with web search and fetch
tools, and the results were then reviewed. The limits of that process matter.

- Some papers were read in full. Others were truncated by the fetch tool (typically
  at about 100k characters), came back as summaries written by an intermediary model,
  or could not be parsed. Where this applies it is noted below.
- Numbers tagged **[R]** were read from a paper's text or table by an agent.
  Numbers tagged **[A]** were read from the NASA Exoplanet Archive overview page,
  which quotes a paper, and numbers tagged **[N]** were not obtained. **[D]** means
  derived by the agent and not published.
- The arXiv ids, titles, first authors and years cited here were checked directly
  against the arXiv API. The numbers inside the papers were not independently
  re-read, and rest on the agents' reports.
- A fourth source, the dynesty FAQ, was fetched directly.

## Papers read

| Paper | arXiv | What it was used for |
|---|---|---|
| Hayes et al. 2021, *TransitFit: combined multi-instrument exoplanet transit fitting for JWST, HST and ground-based transmission spectroscopy studies* (MNRAS 527, 4936, 2024) | 2103.12139 | Method. Full text read (19 pages). |
| A-thano et al. 2026, WASP-43 b transit timing and transmission spectrum | 2604.05907 | SPEARNET use of TransitFit with TESS and JWST. Full text read, some figure and table content skipped by the PDF extractor. |
| A-thano et al., WASP-11 b transit timing and optical transmission spectrum | 2604.05570 | TransitFit with TESS and ground data. Full text read. |
| A-thano et al. 2023, HAT-P-26 b | 2303.03610 | TransitFit settings, 1000 live points for 85 curves. Full text read. |
| Feinstein et al. 2023, WASP-39 b JWST NIRISS | 2211.10493 | JWST white-light fits and reference values. PMC text, truncated at about 100k characters. |
| Rustamkulov et al. 2023, WASP-39 b JWST NIRSpec PRISM | 2211.10487 | As above. |
| Ahrer et al. 2023 (NIRCam) and Alderson et al. 2023 (NIRSpec G395H), WASP-39 b | 2211.10489, 2211.10488 | Systematics, errors and limb darkening in JWST analyses. PMC text, truncated. Parameter tables not extractable. |
| Faedi et al. 2011, WASP-39 b discovery | 1102.1375 | Reference values. |
| Maciejewski et al. 2016 | 1603.03268 | Reference values. |
| Kirk et al. 2019, LRG-BEASTS WASP-39 b | 1908.02358 | Reference values. |
| Carter et al. 2024, WASP-39 b benchmark JWST spectrum | 2407.13893 | Values only via the Archive page. The PDF was unreadable. |

Not read at all: the Eureka! and tshirt papers, the dynesty papers, ADS lists of works
citing TransitFit, and the Firefly code itself has no paper. No paper citing Firefly
was found.

## Verdict on each methodological choice

| Choice in Firefly | Verdict | Evidence |
|---|---|---|
| P, t0, a, inc shared across all data. Rp/R* and limb darkening per filter | **Supported** | The TransitFit paper fits "the global parameters of P, t0, a/R* and i, as well as the filter-specific Rp/R* and LDC". |
| Coupled limb darkening, quadratic law | **Supported** | The paper advocates coupled mode "whenever feasible". Independent against coupled changed Rp/R* by up to 8% for WASP-127 b. |
| Boxcar bandpass for each JWST mode | **Supported, with a caveat** | The paper allows box filter profiles and recommends the equivalent width when no profile exists. The ERS papers use throughput-weighted ExoTiC-LD or 3D-model coefficients and warn that fixed theory coefficients can bias depths. |
| Folded mode for many epochs | **Supported** | Designed for TESS-like multi-epoch data (paper Sec. 2.5). |
| 2nd-order polynomial detrend | **Supported as one accepted option** | Used for JWST and TESS in TransitFit-based work. Published JWST analyses usually add ramp trimming, a tilt or step term, and decorrelation against detector position. |
| Re-centring the t0 prior on the data, narrowing the P prior | **Supported** | The WASP-127 b analysis scaled t0 "to match the time span of the raw lightcurves, to reduce extrapolation". The paper fixes P only in its TTV workflow. |
| White-light curve to set orbital parameters | **Supported** | Each ERS paper fits orbital parameters on a white-light curve. |
| nlive about 10 per dimension | **Supported (dynesty)** | The dynesty FAQ gives a minimum of ndim+1, roughly 2×ndim as safe for ellipsoid bounds, about 10×ndim per mode for slice-type sampling. TransitFit says high dimensionality "leads to instability". The paper gives no nlive number. |
| One TransitFit run across TESS and JWST with a single ephemeris | **No precedent found** | The paper's multi-instrument example shares parameters between JWST and HST, both from one 2022 epoch. The WASP-43 b paper fitted ground, HST, TESS and JWST in separate runs, citing memory limits, then took weighted means. |
| Single ephemeris, no TTVs, across years | **Supported but flagged** | The paper says the basic mode "will fail to produce an accurate result" if TTVs are present and that TransitFit cannot detect them. Its TTV workflow fixes P from a no-TTV fit and fits a t0 per epoch. |
| Constant flux error from point-to-point scatter | **Partly addressed** | ERS analyses fit a jitter or scatter term or rescale errors, and TransitFit's own method fits an error-rescaling term. Fits including JWST now enable `error_scaling` by default (a per-curve jitter with limits 1e-7 to 1e-2). The constant estimate is still the starting point, red noise is not modelled, and the TESS-only path does not use it. |
| LDTk uncertainties | **Addressed for JWST fits** | The paper inflates the LDTk uncertainties by 10x for JWST. **[Erratum 2026-12-13: it used 10 for all five of its systems, ground and TESS included.]** Firefly now applies a 10x multiplier by default when JWST is included, and not for TESS-only fits. |
| Median-normalised flux | **Partly supported** | TransitFit fits a per-curve normalisation constant and offers a median-normalisation option, which we avoid because of the bug below. |
| `_whtlt` product as the data | **Questionable** | The JWST pipeline docs say the step "sums the spectroscopic flux over all wavelengths in each integration". Units, column names and validated science use are not documented. |
| Detrending limits of [-1, 1] | **Not addressed** | No paper states the limits. They were chosen empirically (see below). |

## WASP-39 b reference values

These are the values our fits were compared with. Only the **[R]** rows should be
treated as read from the papers.

| Source | a/R* | i (deg) | Rp/R* | P (d) | Notes |
|---|---|---|---|---|---|
| Faedi 2011 | [D] about 11.7 | 87.83 +0.25/-0.22 [R] | depth 0.0211, [D] about 0.145 | 4.055259 ± 0.000009 [R] | T0 HJD 2455342.9688 ± 0.0002 [R] |
| Maciejewski 2016 | 11.37 +0.24/-0.20 [R] | 87.75 +0.27/-0.20 [R] | 0.1457 +0.0015/-0.0016 [R] | 4.0552765 ± 0.0000035 [R] | Red-filter curves, Table 2 |
| Kirk 2019 | 11.5 +0.19/-0.21 [R] | 87.83 +0.2/-0.19 [R] | 0.144636 +0.0017/-0.0018 [R] | not fitted | White light, optical |
| Feinstein 2023 (NIRISS SOSS, order 1) | 11.372 ± 0.015 to 11.419 ± 0.026 across six pipelines [R] | b = 0.444 to 0.454 [R] | 0.14508 to 0.14602 [R] | not fitted | t0 = 2459787.5567 [R] |
| Rustamkulov 2023 (PRISM, 3 to 5.5 µm) | 11.582 ± 0.010 [R] | b = 0.44537 ± 0.00195 [R] | not in Table 1 | fixed at 4.0552941 [R] | |
| Carter 2024 | 11.390 ± 0.012 [A] | 87.7369 [A] | not obtained [N] | 4.0552842 ± 0.0000035 [A] | Joint NIRISS, NIRCam and NIRSpec fit |
| Mancini 2018 (the Archive source) | not fitted | 87.32 ± 0.17 [A] | not fitted | 4.0552941 ± 0.0000034 [A] | |

Two cautions follow from this. The NASA Archive values our pipeline uses as priors
for WASP-39 b (period 4.0552941, inclination 87.32) trace to a single source,
Mancini 2018, whose period is the outlier among the sources above (about
1.4×10⁻⁵ d higher than Maciejewski, Carter and others) and whose inclination is low
compared with every other source. And Rp/R* depends on wavelength, so a broadband
number such as 0.145 is only a comparison for similar bands. Kirk's 430 to 600 nm bin
is 0.1423, for example.

## How our fits compare

All fits are single runs of WASP-39 b. TESS is sectors 51 and 91 (SPOC, 120 s). JWST
is NIRISS SOSS order 1, programme 1366. The same three modes for WASP-43 b, compared
with the SPEARNET paper, are in `docs/wasp43b-report.md`.

| Mode | nlive | a/R* | i (deg) | Rp/R* | P (d) |
|---|---|---|---|---|---|
| TESS | 800 | 11.38 | 87.76 | 0.1429 | 4.055277 |
| JWST (NIRISS) | 800 | 11.45 | 87.79 | 0.1449 | prior-dominated |
| TESS + JWST | 800 | 11.42 | 87.77 | 0.1434 (TESS), 0.1449 (JWST) | 4.0552806 |

The JWST-containing rows use `error_scaling` and the 10x LDTk multiplier (the defaults
now). Earlier runs at nlive=400 without them gave 11.51, 87.89 and 0.1425 for TESS,
11.48, 87.82 and 0.1448 for JWST, and 11.44 and 87.78 for the joint fit, so the
change moved a/R* by at most about 0.1 and the inclination by at most about 0.13
degrees. The JWST Rp/R* uncertainty roughly doubled (about 8e-5 to 1.6e-4).

- a/R* and the inclination lie within the spread of published values. The NIRISS
  a/R* of 11.45 is about 0.03 to 0.08 above Feinstein's six-pipeline range (11.372 to
  11.419), which is inside the spread between sources.
- The TESS Rp/R* is about 2σ below Maciejewski's value. A band and limb-darkening
  effect is plausible, but we did not test it.
- The JWST-only fit recovers a t0 of 2459787.5566 (nlive=400 run), which matches
  Feinstein's 2459787.5567 to the precision that paper quotes.
- The JWST-only period is dominated by the narrow prior and is not a measurement.
- The fitted joint period (4.0552806) is consistent with Maciejewski (4.0552765) and the more
  precise ephemerides quoted on the Archive page, and is not consistent with the
  Archive value.
- The JWST fit is insensitive to nlive between 50 and 400 (it has 5 parameters, run
  before `error_scaling` was added).
  The TESS-only and joint fits are not: at nlive=50 two identical TESS-only runs gave
  different phases, and the joint fit landed at the wrong phase.

## Known limitations

1. **Uncertainties are probably still too small.** The flux error starts as one
   constant taken from the point-to-point scatter, so it ignores red noise and any
   systematics. For fits including JWST, `error_scaling` (a fitted per-curve jitter)
   and a 10x LDTk uncertainty multiplier are now on by default. The fitted NIRISS
   jitter was tiny (about 8e-6 for JWST-only and 2e-5 for the joint fit, as a fraction
   of the flux), so the larger errors come mostly from the LDTk multiplier, and red
   noise is still not modelled. The TESS-only path uses neither. The error bars in the
   results files should not be quoted without that caveat.
2. **Systematics are barely modelled.** There is no ramp trimming, tilt or step
   handling, or decorrelation against position. The residuals show structure of
   about 0.08% near ingress and egress in the JWST panel.
3. **The data product.** `_whtlt` is a convenience sum over all wavelengths. Its
   flux units are undocumented, and it carries any extraction systematics in
   `_x1dints`.
4. **Limb darkening and bandpass.** The bandpasses are approximate boxcars. MIRI
   (5 to 12 µm) may fall outside the wavelength range of the stellar models LDTk uses.
   This is untested.
5. **Joint fit.** A single ephemeris is assumed across missions that are years apart
   (about three years for the WASP-39 b data used here). Drift or TTVs between
   missions would show up as a phase offset. Measured on WASP-39 b (ADR 0005): the
   joint fit puts NIRISS 19 s from its own best t0, and the TESS-only ephemeris
   projected to the NIRISS epoch agrees with it within 0.2 sigma (37 s of +-202 s), so
   no mission-to-mission drift is detected. The per-filter fits show the folded fit
   leaves NIRISS 134 s (3.6 sigma of its own fit) from the ephemeris it was folded with
   (ADR 0010), so part of that offset is TransitFit's folded mode, which Firefly now
   avoids for one-visit filters and checks after every folded run. The joint fit is a
   Firefly extension.
6. **Priors from the Archive.** The period prior is centred on the Archive value, and
   for WASP-39 b that value is questionable (above). The fit still recovered
   about 4.05528. Until ADR 0004 the TESS-only
   path used a looser period prior (sigma = P × 10⁻³), which allowed hours of phase
   drift over a multi-year baseline; it now narrows P and moves t0 as the joint path does.
7. **One planet, one instrument.** Everything above was checked on WASP-39 b only,
   with NIRISS for JWST.

## Problems found in the existing TESS pipeline

Fixed in this work:
- `_fits` retried the FITS download forever in a bare `except`, so a TLS failure
  (astropy verifies only against certifi, which breaks behind a corporate proxy)
  looked like a silent hang. It now makes five attempts, falls back to `requests`,
  prints each failure and raises.
- `float()` on a one-element Series raises in pandas 3, which crashed `_retrieval`
  after a successful fit.
- `read_fitted_lc` built its table by concatenating onto an empty
  `DataFrame(columns=...)`, which leaves every column as object dtype in pandas 3
  and breaks `sigma_clip`.
- Archive downloads had no timeout (exoplanet.eu streams at about 7 KB/s). They now
  have a deadline and fall back to a cached copy, and `_load_csv` tolerates a missing
  archive.

- A transient failed download left a zero-byte spectrum in the LDTk cache, after which
  LDTk failed with "Empty or corrupt FITS file" on every run. The multi-mission path
  now deletes cached spectra under 2 KB before fitting.
- NIRSpec `_whtlt` files hold one set of columns per detector, which the reader did
  not handle. For the WASP-43 b observation (programme 1224) the NRS1 flux is also
  unusable (negative, with scatter of about 100%). The reader now handles the layout
  and rejects such a detector.
- With `nprocs > 1`, forked TransitFit workers sat idle at 0% CPU for over 20 minutes.
  Starting Python with `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1`
  fixed it (workers at about 100% CPU). The cause is assumed, not isolated, and
  Firefly can only warn.

Found and not fixed:
- NIRSpec fits are unsupported when one detector is bad. Using only the good detector
  needs a per-detector bandpass (for example NRS2 alone covers only part of G395H).
- (Three archive-helper bugs were listed here: a name and link mismatch in
  `_download_archive`, `download_archive_threaded_execute` looping over five of six
  archives, and `_tic()` raising `NameError` outside the pipeline. They were fixed
  afterwards on the `fix/archive-bugs` branch, with tests in
  `tests/test_archive.py`.)
- TransitFit 3.4.1's `median_normalisation` crashes on `None.flux` whenever there is
  more than one filter, because its (telescope, filter, epoch) array is sparse.
  Firefly normalises the split curves itself to avoid it.

## Choices that were made empirically

- **Detrending limits.** [-1000, 1000] (the TESS setting) let the polynomial run
  away on flux normalised to 1. [-1, 1] fixed the JWST fit. This is a working value,
  not a published one.
- **nlive.** nlive=50 with 25 to 34 free parameters gave unreliable results and
  nlive=400 converged. That agrees with the dynesty guidance of about 10 live points
  per dimension (250 to 340), but no TransitFit paper gives a number.
- **Period and t0 priors.** Narrowing the period prior and moving t0 to the data
  epoch fixed a wrong-phase joint fit. The change is consistent with the WASP-127 b
  precedent but the exact sigma (the Archive uncertainty) is our choice.

## Suggested next steps, most useful first

1. **Inflate the LDTk uncertainties: done.** `ldtk_uncertainty_multiplier` defaults to
   10 for JWST-containing fits. Still open: decide whether TESS-only fits should use
   it too, and whether the multiplier should differ per filter.
2. **Fit the error scale: done.** `error_scaling` is on by default for those fits, with
   tight limits because its prior is uniform. Still open: compare the resulting error
   bars with published ones, and add a red-noise treatment (for example a Gaussian
   process), since a jitter term does not capture correlated noise.
3. **Test the joint assumption directly.** Fit TESS and JWST separately, as the
   SPEARNET WASP-43 b paper does, and compare the mid-times against the linear
   ephemeris. A TESS-only plus JWST-only weighted mean could be offered as a
   cross-check next to the joint fit. If they disagree, move to `allow_ttv` with one
   epoch per transit.
4. **Handle JWST systematics.** Trim the first integrations (ramp), add a tilt or
   step term, and choose the detrending order with a model comparison such as BIC.
   Alternatively build the white-light curve from `_x1dints` with a fitted jitter
   term, instead of using `_whtlt`.
5. **Better limb-darkening input.** Replace the boxcars with each mode's throughput
   curve, check TransitFit's requirement of at least four profile points, and compare
   against ExoTiC-LD coefficients.
6. **Spectroscopic channels.** Bin `_x1dints` into wavelength channels and treat each
   as a filter. This is what TransitFit was designed for and how the published JWST
   work uses it. The files are large (about 100 MB to 1.3 GB per observation).
7. **Test beyond WASP-39 b.** WASP-96 b is the JWST target in the TransitFit paper and
   gives a direct comparison. Try NIRCam, NIRSpec and MIRI, particularly the MIRI
   bandpass against LDTk's coverage.
8. **Automatic nlive.** Warn, or scale the default, when nlive is below about
   10 per free parameter.
9. **Check the Archive period.** Warn when the Archive period differs from a recent
   ephemeris, since the joint fit's period prior is centred on it.
10. **Tests and packaging.** Add regression tests using saved WASP-39 b data and unit
    tests for the bandpass lookup, normalisation and priors. Pin `transitfit>=3.4.1`,
    declare `requests`, correct the dependency names in the README, and revisit
    `requires-python`.
11. **Archive-helper bugs: done** (fixed with tests). The `kep` archive is still
    downloaded although nothing reads it, so it could be removed too.
