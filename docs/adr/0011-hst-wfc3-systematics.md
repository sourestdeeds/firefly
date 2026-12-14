# 0011: HST WFC3 systematics model, and HST in a fit alone

- Status: Accepted (the row on HST in a fit alone is superseded by ADR 0014)
- Date: 2026-12-07

## Revision 2026-12-13 (ADR 0032)
The way a user reaches the model changed: HST is a mission, `mission='hst'`, and an external entry with `systematics: 'wfc3'` is refused. The model, the trimming and the validation below are unchanged; the text below describes the earlier route.

## Feature
Fit reduced WFC3/IR G141 spatial-scan light curves (from Iraclis or any other reduction)
with the systematics model that the TransitFit paper used for WASP-43 b. The curves come
in through `mission='external'` (ADR 0009); this adds the model, a scan-direction column
and the trimming the paper applied.

## Scientific basis
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139), Sec. 3.4 and
  Table 6 (read from the text, 2026-12-07). Six WFC3 G141 transits of WASP-43 b
  (Kreidberg et al. 2014), 1.135 to 1.158 micron, 469 points, folded mode, coupled
  quadratic limb darkening. The first orbit of each visit and the first exposure of
  each orbit are discarded. The systematics model (their Eq. 29) is
  F_sys = (S + v1 t_visit + v2 t_visit^2)(1 - exp(-a t_orb - b)), S = 1 for forward
  scans and s for reverse. The overall scale is left to TransitFit's normalisation,
  because a scale inside S would be degenerate with it. Table 6 (TransitFit):
  P 0.81348, t0 2456601.0272, Rp/R* 0.15764, a/R* 4.951, i 82.44. The paper says
  Rp and a differ from Kreidberg et al. (0.1597, 4.872, 82.1).
  **Correction (2026-12-07, raw text read for the reference register,
  `docs/reference-values.csv`):** the paper *suggests* why, and does not test it: Kreidberg et al.'s
  detrending lacks the v2 term and is not fitted with the transit, only Rp/R* and a linear
  limb-darkening coefficient are free, the period is fixed (Blecic et al.), and i, a and t0 come from
  white-light fits. The six transits are **three primary transits and three full-orbit phase curves**
  of programme 13467 (so "which six" is known in structure, not by observation id). The paper's i
  has an asymmetric error (+0.01, -0.76), which makes our 81.0 +- 0.2 about 1.9 sigma of its lower
  side; a/R* 4.951 (+0.026, -0.034) against our 4.53 +- 0.06 is still about 6 sigma. The model of
  Eq. 29 follows Kreidberg et al. ([arXiv:1805.00029](https://arxiv.org/abs/1805.00029), AJ 156, 17; id and
  title checked against the arXiv API, Sec. III.2.1 read from the raw text), not the 2014 paper: the same
  form with a normalisation c multiplying S(t), and the first orbit of each visit and the first exposure of
  each orbit dropped "following common practice".
- A-thano et al., [arXiv:2604.05907](https://arxiv.org/abs/2604.05907) (SPEARNET, WASP-43 b):
  fits each dataset separately and combines the results. This is the support for the
  decision on the ephemeris below.
- No published fit of HST together with TESS or JWST in one TransitFit run with a shared
  ephemeris was found. The paper's WASP-96 b section fits JWST and WFC3 jointly, but
  from a different reduction and without that model; it was not re-read for this ADR.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The model is a callable class in `firefly/hst.py`, called as TransitFit calls any custom model: `f(lightcurve, q0..q4, t0, P)`, returning the corrected flux, `flux / F_sys` | Read from `lightcurve.py` and `_likelihood.py` in the pinned commit: the function gets the curve and returns the flux that is compared with the transit model. A class instance pickles, which a closure would not for `nprocs>1` under spawn. TransitFit divides the flux but not its error, so the errors are off by F_sys, within about 0.2% for the real visit's coefficients | Upstream's `hst.py` pattern of module globals |
| **One limits pair `[-1, 1]` for the model's five coefficients, mapped inside the callable:** s = 1 + 0.1 q0, v1 = q1, v2 = q2, a = 500 (q3 + 1) per day, b = 10 (q4 + 1) | TransitFit's `Retriever` requires `detrending_limits` to be an array of shape (n models, 2), so a pair per coefficient is rejected (`retriever.py` lines 222 to 226) even though `priorinfo.py` could use it. The real visit fits s 1.0022, a 271 per day, b 6.3, which upstream's blanket +-10 cannot reach. A linear map keeps uniform priors uniform and keeps a and b non-negative, so F_sys stays positive. The output tables therefore show q, not s, v1, v2, a, b | A pair per coefficient (rejected by TransitFit); a log-rate |
| The model is declared `['custom', f, [1..5], [1..5], [1..5]]` | In `priorinfo.py` a coefficient depends on the telescope, filter and epoch only if its index is listed, so the empty lists the docstring seems to suggest would share one set of five coefficients across every visit. Each visit has its own ramps and scan offset | Empty lists. The tests check that each visit gets its own set |
| The scan direction, time in the visit and time in the orbit are recorded from the whole, untrimmed visit by `Wfc3Systematics.add` and looked up by time; a time that was not recorded raises | TransitFit passes only the curve. Taking the structure from the surviving points would shift an orbit's start if anything dropped its first point, and one per-curve `b` cannot absorb a shift in one orbit. Per-filter pre-fits and `all` mode use each curve's original times; the folded joint fit runs with detrending off, so folded times never reach it. Firefly does not clip external curves | Interpolating; guessing |
| Trimming happens in the data, as the paper did, and is reported: the first orbit of each visit and the first exposure of each later orbit; a new orbit starts where the step exceeds twice the median step | The paper's rule; the split is the one upstream's `hst.py` uses. The count dropped is printed | Fitting the first orbit |
| `systematics: 'wfc3'` on an external entry. Its file must have an `epoch` column naming the visit and a `scan` column (1 or -1); `detrended` may not also be set | One visit per curve, whole: the other route cuts a file at an ephemeris guess. Explicit per entry, nothing guessed from the telescope | Detecting HST from the file |
| **Superseded by [ADR 0014](0014-hst-in-a-joint-fit.md).** ~~A fit that includes `systematics: 'wfc3'` curves may not include any other mission or any entry without it~~ | Visits years apart need an ephemeris from their own data (the WASP-43 b paper fits datasets separately), and ADR 0010 shows a shared period that nothing measures bends the geometry. Per-visit t0 (`allow_ttv`) conflicts with the ban on `fit_ttv` in multi-mission fits, which this does not loosen. Raises with the reason | Allowing it with a warning |
| `ldtk_uncertainty_multiplier` defaults to 10 when a `wfc3` entry is present | The TransitFit paper inflates it for HST as for JWST, and `config.resolve` already says so | Leaving 1 and documenting it | **[Erratum 2026-12-13: the paper used 10 for all five of its systems, ground and TESS included; see docs/literature-notes-2026-12-13.md.]**

## Expected behaviour
HST visits fitted alone, with three or more curves in the one filter, run in folded mode
as the paper did (fewer: the rule of ADR 0010 applies). Each curve prints the points
dropped. A missing `scan` column, a value other than 1 and -1, or a mixed fit raises
`ValueError` before any download.

## Verification
- 25 tests in `tests/test_hst.py`: the model against the formula and the real visit, the
  trimming, the lookup (a time that was not recorded raises, the structure comes from the
  whole visit), pickling, the reader and its refusals, the run's model and limits, the
  pipeline's data-paths file, and two real `run_retrieval` calls with `nprocs=2` and
  plotting on (`all` with 2 visits and `folded` with 3, each visit given its own five
  coefficients and the injected depth recovered within 0.01). They take about 4 minutes.
  Making the sharing lists empty was caught: the coefficients then had no epoch.
- Real data through `firefly()`: the three WASP-43 b primary-transit visits of programme
  13467 (iccz30, iccz31, iccz32), reduced with Iraclis 1.5.4 in a fresh Python 3.12
  environment with the network blocked, fitted at nlive 800 in `folded` mode, no traceback.
  21 of 75 exposures dropped per visit, as `usable` gives. Fitted s 1.0019 to 1.0022
  (the 0.2% scan offset), a 160 to 550 per day, b 6.2 to 6.9, no q near a limit, jitter
  2e-5 to 1e-4. The folded curve is centred at phase 0 with residuals of 1.3e-4 (before the
  model 1e-3 on the fixture visit).

| | a/R* | i | Rp/R* |
|---|---|---|---|
| White light, 1100 to 1650 nm, 3 visits (this work) | 4.53 ± 0.06 | 81.0 ± 0.2 | 0.1591 ± 0.0005 |
| One bin, 1137 to 1158 nm, 3 visits (this work) | 4.12 ± 0.18 | 79.8 ± 0.7 | 0.1609 ± 0.0013 |
| TransitFit paper, Table 6, 1135 to 1158 nm | 4.951 | 82.44 | 0.15764 |
| Kreidberg et al. 2014 ([1410.2255](https://arxiv.org/abs/1410.2255)), as quoted in that table | 4.872 | 82.1 | 0.1597 |

  Our depth agrees with both (0.1591 to 0.1609 against 0.1576 and 0.1597), but a/R* and i
  are lower than either, by 0.3 to 0.8 in a/R*, more than our errors. The paper finds
  a and Rp different from Kreidberg et al. and suggests reasons it did not test (see the
  correction above); its data are six transits (three primary and three phase curves) and 469
  points against our three and 162. The SPEARNET WASP-43 b paper (arXiv:2604.05907, Table 5), fitting
  HST data with TransitFit, gives a/R* 4.896 +- 0.005 and i 82.35 +- 0.02, so our lower geometry is not
  a quirk of one paper's reduction. The Iraclis
  bin used (11372 to 11583 angstrom) is close to, not the same as, the paper's band (11350
  to 11580). So this validates the model's mechanics and the depth, not the geometry, which a
  fit of one narrow WFC3 band cannot pin down.
- Not verified: the ephemeris (t0 is on the data, at 13 periods from the paper's t0, and P
  was held to the archive's 1e-6); fits of fewer than three visits; any joint fit (refused);
  `check_fold` (one filter, so it does not run); STIS or other WFC3 grisms.
