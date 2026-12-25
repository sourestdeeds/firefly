# 0028: Kepler, K2 and CHEOPS light curves

- Status: **Accepted 2026-12-15 with stated deviations** (the first real fits do not meet the acceptance test as written, see "The first real fits" and the investigation of KELT-11 b; K2 stays experimental); originally Proposed (2026-12-13; written at the owner's request, who asked on 2026-12-11 for these missions after the archive and prior work, and on 2026-12-13 for the ADR and then for the code that is scientifically required). Kepler, K2, CHEOPS and the exposure smearing are built (see "Built so far"); two real fits have been run (TrES-2 b on Kepler, KELT-11 b on CHEOPS), no K2 fit.
- Date: 2026-12-13

## Feature
`firefly('<planet>', mission=['kepler'])`, `'k2'` and `'cheops'`, alone or together with TESS and JWST, fetching
public light curves with nothing hand-edited, in line with the goal in CLAUDE.md. Each is a `Mission` subclass
registered in `MISSIONS` (`firefly/missions/base.py`), so the retrieval, folding and plotting code is shared.
Today the `kep` archive (K2 names) is downloaded and nothing reads it.

## Scientific basis
Checked against the arXiv API on 2026-12-13 (id, title, first author). "Read" means the PDF text was extracted
and the passage named below was read; no summarising tool was used.

| arXiv | Paper | What it supports here | Read |
|---|---|---|---|
| 1001.0268 | Koch et al., Kepler Mission Design, Realized Photometric Performance, and Early Science | Kepler response above 5% only from 423 to 897 nm (bandpass section and Fig. 1); long cadence 1765.80 s (270 integrations), short cadence 58.86 s (instrument table) | those passages |
| 1402.5163 | Howell et al., The K2 Mission | K2 takes 30-minute and 1-minute cadences; roll drift corrected every 12 h, thruster momentum dumps every two days (the origin of the K2 pointing systematics) | those passages |
| 1408.3853 | Vanderburg & Johnson, a technique for two-wheeled Kepler photometry | Systematics in K2 depend on the star's position on the detector, parametrised by arclength; the method behind the K2SFF products | arclength section only |
| 2009.11633 | Benz et al., The CHEOPS mission | Instrument description; nominal wavelength 750 nm; one scattered-light example on a roll angle range | partly |
| 2111.08828 | Maxted et al., pycheops | CHEOPS data are archived at DACE and fetched with python-dace-client (public data for general users); trends in count rate depend on roll angle, background, temperature and position; CHEOPS is nadir-locked so the field rotates once per orbit | Sec. 2.1 and 2.4 |

**SPEARNET-group evidence for K2: Yang et al., 2409.07865** (K2-237 b; Kerins, Awiphan, A-thano among the
authors). It fits K2 and TESS timings with its own MCMC, **not TransitFit** (which is why an arXiv search for
"TransitFit" cannot find it). Read (Sec. 2.2): outlier clipping at 5 times the local MAD (11 points TESS, 5
points K2); a Gaussian-process detrending and a linear one; K2 curves with no ingress or egress dropped
because of the 30-minute sampling; and the statement that 30-minute cadence "could induce extra
uncertainties to some transit parameters, e.g., transit depth (Kipping 2010)" while timings are not much
affected. Which K2 product they used was not found in the text read. No SPEARNET paper fitting Kepler or
CHEOPS data was found. TransitFit's own paper (2103.12139) takes any filter file, which is what is used here.
**Kipping 2010, arXiv:1004.3741** (title checked against the arXiv API: "Binning is sinning: morphological
light-curve distortions due to finite integration time"): the standard reference for the smearing; **not read**.
**Not read:** the Kepler pipeline and PDC papers (1203.1382, 1203.1383, 1001.0258; ids checked, texts not
opened), EVEREST (1607.00524), the CHEOPS bandpass itself (no response curve was obtained; the figure 330 to
1100 nm is from memory and must not be used until a file is found), and whether K2 uses the Kepler response
unchanged (assumed because it is the same detector; not stated in the text read). The choices below on
detrending and error handling have **no published support for TransitFit** and are marked as such.

## Acceptance test (written before the work)
Right: the project goal applied to these data. Three scoreboard planets are in the Kepler field (TrES-2 b,
Kepler-7 b, KOI-94 d) and KELT-11 b has a published CHEOPS transit (Benz et al., 2009.11633, which also drops
exposures in a roll-angle range with scattered moonlight). For each, adding the new mission to the fit with
nothing edited finishes with no traceback, keeps every folded panel at phase 0, and moves a/R\*, inclination and
Rp/R\* no further from the published values than that planet's baseline fit (ADR 0023, one run each). Which
of these MAST and DACE actually serve is to be probed first.
Wrong: any of those off by more than 3 sigma with a fitted jitter pinned at its limit, or a filter dropped
silently. An unreachable archive must produce a clear message, not a hang or a bare traceback.
No fit is run while the baseline queue (ADR 0023) is running; until then only the offline tests below apply.

## Decisions (proposed)
1. **Kepler and K2: MAST through astroquery**, light curve files (PDCSAP flux, quality flag 0), one filter
   `Kepler` with the 423 to 897 nm response as a filter file like `TESS_filter.csv`. Rejected: pixel-level
   reductions (out of scope).
1a. **Exposure smearing (found by checking the installed TransitFit, 2026-12-13).** TransitFit builds
   `batman.TransitModel(params, times)` in `_likelihood.py` (line 77) and `io.py` with **no supersampling or
   exposure time**, so a 30-minute Kepler or K2 long-cadence point is modelled as an instant. By Yang et al. and
   Kipping 2010 that biases depth and shape (so Rp/R\*, a/R\* and inclination), not the mid-time. Options: (a)
   short cadence only (58.86 s, Koch; only some targets have it); (b) long cadence with supersampling added to
   the TransitFit fork (sourestdeeds/TransitFit-firefly) or to Firefly's call; (c) long cadence as is, with
   a stated bias. **Open: not decided; (c) is rejected for anything but timing.** Needs a test on a planet
   with both cadences (the same transits at both, compare the fits).
2. **K2 uses a systematics-corrected product, not raw SAP.** Which product (K2SFF 1408.3853, EVEREST) is open:
   to be decided by what MAST serves for the chosen planets. No published test of TransitFit on either.
2a. **Time reference.** Read `BJDREFI` and `BJDREFF` from each FITS header; do not hardcode the Kepler offset.
3. **CHEOPS through DACE** (`dace-query`), public data only, now a dependency (the owner agreed 2026-12-13); if the
   package is missing the mission says what to install. Detrending: TransitFit's polynomial in time only at first; roll-angle terms
   (Maxted, Sec. 2.4) are left out of this ADR and listed as the first thing to add if fits show roll residuals.
4. **One filter per instrument**, as in CLAUDE.md. `density_cadence` is the median step, which differs by 10x
   from TESS, and the plots stay per filter (missions are never pooled).
5. **Joint fits** with TESS and JWST are Firefly's own extension (no precedent), as stated for TESS plus JWST (with the correction of 2026-12-15 in ADR 0001).
6. Fixed-period and eccentricity rules follow ADR 0020 and 0025 unchanged. Kepler and K2 add nothing to the
   rule that a transit cannot measure `e`.

7. **Config defaults (`firefly/config.py`): decided, no new rule.** Kepler, K2 and CHEOPS go through `MultiRetrieval`,
   whose defaults suit them because each curve is divided by its median: detrending limits +-1 (TESS's +-1000 is for flux
   in e-/s and lets the polynomial run away), `error_scaling` on (the pipelines' errors are photon noise only: 160 ppm
   against 308 ppm scatter for CHEOPS), LDTk uncertainty multiplier 1 (the TransitFit paper inflates it for JWST and HST
   only), and a circular orbit unless the archive detects `e` (ADR 0020). A test pins these.
   `kepler_cadence` ('long' or 'short', default 'long') is a `firefly()` argument and `FitConfig` field; any other value
   raises before any download.
8. **Curve count: no cap by default (decided 2026-12-13 on this evidence; revisit with a real timing).** Kepler-7 b gives
   267 curves and 29,837 points. (a) Information: a Fisher matrix on the real Kepler-7 b time stamps and errors, for
   Rp/R\*, a/R\*, inclination and t0 with the limb darkening and P fixed, gives sigma(Rp)/Rp, sigma(a)/a and sigma(i)
   (deg) of 0.0069, 0.0267, 0.46 for 5 curves; 0.0033, 0.0128, 0.22 for 20; 0.0019, 0.0074, 0.13 for 60; 0.0009, 0.0034,
   0.06 for all 267 (a lower bound: the free limb darkening and the red noise are not in it). It falls as 1/sqrt(N), so no
   N is a natural stopping point, and 60 curves would cost a factor 2 in precision. (b) Cost: one batman light curve
   of 10,680 points takes 0.18 ms unsmeared and 2.57 ms with the factor 14, so the model is 14 times dearer; that is
   not the whole cost of a fit, which was not timed. WASP-18 b (224 curves, TESS) took 7.5 h, so a Kepler fit of this
   size is hours, not days, as far as these numbers say. A cap would be a guess; `curve_sample` is there for a quick
   look. To be checked by one real fit.

## Probe results (2026-12-13)
- MAST by planet name returns nothing for Kepler (`target_name='Kepler-7'`, `'TrES-2'`, `'KOI-94'`: 0 rows). By
  `target_name='kplr<KIC, 9 digits>'` with `project='Kepler'`, `dataproduct_type='timeseries'` it returns
  rows (5 each for the three KIC numbers tried; provenance `Kepler` and `KEPSEISMIC`, so the product must be
  filtered by provenance). **The three KIC numbers were typed from memory, and that they belong to these
  planets is not verified**: the KIC must come from an archive column (the NASA tables carry one) before any
  code relies on it. K2 (EPIC names, `ktwo`) was not probed.
- DACE (`dace.unige.ch`) answers with HTTP 200 from here. `dace-query` 3.0.2 downloads from PyPI; nothing was
  installed and no CHEOPS query has been made. Whether a given public CHEOPS light curve can be fetched without
  a login is not yet known.

## Built so far (2026-12-13)
- `firefly/missions/kepler.py`: `KeplerMission` and `K2Mission`. MAST search by the archive's position (a cone of
  0.003 deg, nearest target of the mission's own provenance, so neighbours and the HLSPs that sit nearer are not
  picked). Kepler: the target's tar, one file per quarter, short cadence where it exists else long; K2: the Kepler
  team's PDCSAP file per campaign. Time is TIME + BJDREFI + BJDREFF from the file's header; points with SAP_QUALITY
  other than 0 or a non-finite value are dropped. Live check: Kepler-7 b gave 18 quarters (6 short cadence) and K2-237 b
  2 campaigns; folded on the archive ephemeris the transit sits within half a 0.005-phase bin of phase 0. The tar
  members are read in memory and never extracted by path.
- Filters: `firefly/data/Filters/Kepler_filter.csv` and `CHEOPS_filter.csv`, written from the response table that
  ships with pycheops 1.1.27 (GPL-3.0, the same licence as Firefly; **the table's own source is not stated in the
  package**). Checked against Koch: the Kepler table is above 5% of its maximum from 415 to 890 nm on a 5 nm grid,
  against 423 to 897 nm in the paper, so it agrees to one or two grid steps. The CHEOPS table is above 5% from 365
  to 1015 nm; no published number was read to compare it with. K2 uses the Kepler file (same detector; assumed).
- `firefly/supersample.py` (decision 1a, route b done in Firefly, not the fork): while TransitFit runs, `batman` in its
  modules is replaced by a proxy that integrates a model over the exposure of its filter (supersample factor so every
  sub-step is at most 2 minutes, the cadence Yang et al. say adds no parameter uncertainty: 14 for the Kepler exposure).
  **The exposure belongs to the filter, not to the times.** The first version inferred it from the median time step,
  which the advisor pointed out is a few seconds once TransitFit folds a filter's epochs. The mission reads the exposure
  from the file header (INT_TIME x NUM_FRM = 6.0198 s x 270 = 1625 s = 0.01881 d, 92% of the 1765.5 s cadence;
  DEADC 0.9206 in the same header agrees) and `MultiRetrieval` passes `{filter: exposure}` for the filters whose
  mission has one. TESS, JWST, external and short cadence curves have none and are untouched, so the parity tests are
  unaffected. TransitFit builds the models in the likelihood and, again, when it writes the fitted curve that Firefly's
  density plots read, so both are matched to their curves; the dense 1000-point grid it draws for plots is left as it is.
  **Workers:** TransitFit runs batches in a `multiprocessing` pool and each worker builds its own likelihood; macOS
  spawns workers that import TransitFit unpatched, so a patch made in the parent would be lost without warning. The
  patch therefore replaces `retriever._run_batch` with `firefly.supersample.run_batch`, which is picklable by name,
  imports in the worker and applies the patch there; the exposures travel in the environment variable
  `FIREFLY_EXPOSURES`. Shown with a real TransitFit 4.3.0 folded fit (`n_procs=1`): every epoch model (30 points) and
  every folded model (240 points) is built with factor 14, none without. **Not shown:** a parallel (`n_procs>1`) fit
  end to end; the pickling by name and the environment travel are tested in a fresh interpreter only. Not run on the
  fork the baseline uses (`sourestdeeds/TransitFit-firefly`, with `_joint_P_t0`): the worktree venv has the pinned
  upstream commit. The fork was not touched because this session cannot write to it.
- **The sub-exposure rule was wrong and is replaced (2026-12-13, after reading Kipping, arXiv:1004.3741).** The fixed rule (sub-steps of at most 2 minutes, 14 for Kepler) rested on one sentence of Yang et al. Kipping's criterion is that the model's own integration error must be below the observational uncertainty, and it follows the transit: error at a contact point = depth x (exposure / ingress duration) / (6 (N-1)^2). Measured with batman against a 400 sub-exposure model, worst of 13 phasings, at 14 sub-exposures: Kepler-7 b 39 ppm (its error is 87 ppm), **TrES-2 b 109 ppm (its error 80 ppm)**, K2-237 b 127 ppm (300 ppm); at 1 (no smearing) 360 to 1,200 ppm. Now `supersample.required_factor` picks, per filter, the smallest of 1, 3, 5, 7, 9, 11, 15, 21, 31, 41, 61, 81, 101 whose worst error is at most half of the filter's median relative flux error (the half is mine; Kipping's is one), from the transit the priors describe (P, Rp/R* middle of its prior, a/R* from a in AU and the host radius, inclination) and the noise of the curves: **Kepler-7 b 15, TrES-2 b 41, KOI-94 d 7, K2-237 b 15**. TrES-2 b at 41 costs 41 times the unsmeared model per point. If the transit cannot be set up the run says so and uses 15. Not checked: a fit with these factors; the cost of a 41-fold model on a full Kepler fit.
- **Cadence:** Kepler takes one cadence per fit, `long` (every quarter; the default) or `short` (the quarters that have
  it), so a filter never mixes two exposures; `note_exposure` refuses files that disagree. A fit with both Kepler and
  K2 gets **two filters on the same bandpass** (so Rp/R\* and limb darkening are not shared between them): a choice
  made to keep the K2 and Kepler curves apart; it has no published support.
- **Dry run through `prepare_curves` (no fit), 2026-12-13:** Kepler-7 b: 18 quarters, 296 epochs cut, 267 kept (29 had no
  data near a predicted transit), 29,837 points in one filter, fitting mode folded; K2-237 b: 2 campaigns, 22 curves,
  1,373 points, folded. So Kepler-7 b is a fit as large as WASP-18 b (224 curves, 7.5 h) with every point 14 times
  dearer: **decision 8 (a curve cap) is needed before a Kepler planet is fitted by default**; nothing is chosen.
- **CHEOPS built (`firefly/missions/cheops.py`), with the owner's go-ahead to add `dace-query` (now in `pyproject.toml`).**
  DACE answered on retry: the earlier failure to answer (three calls, up to 420 s) was an outage of the service, or of
  `dace-query`'s own calls, which set no timeout, so the mission now wraps them in a 120 s socket timeout and retries.
  (An earlier remark here that the 503 of `obs-webapp` showed the server down was wrong: CHEOPS uses `cheops-webapp-pg`.)
  What a real KELT-11 b run showed: a 10 arcsec position search finds 28 rows, 14 visits in two versions each (V0200 and
  V0300), so the newest of each is used; the by-name search would miss one programme, whose catalogue name is `KELT-11b`.
  The data reduction pipeline's light curve in the default aperture is fetched as a FITS table: BJD_TIME in TT
  (`TIMESYS TT`; the file's own `BJDREF` is absent, the column is a full BJD), FLUX in electrons, 30 s sampling (two 15 s
  exposures), so no smearing is needed. The `obj_date_bjd_vect` that `Cheops.get_lightcurve` returns is BJD - 2400000, a
  different column. Points are kept with pycheops' default flag limits (SAA, temperature, Moon and Sun 0, Earth at most 1,
  cosmic ray at most 2; Maxted et al.). Run through `prepare_curves` (no fit): of KELT-11 b's 14 visits, 13 are eclipse or
  phase curve visits (phase 0.5) and are cut away; the reference transit gives 1 curve of 1,512 points, in 1 filter.
  **Roll-angle detrending is not included**: in that one visit, regressing the out-of-transit flux on time and on sin and
  cos of the roll angle (up to 3 harmonics) changes the scatter from 308 to 305 ppm with amplitudes of 10 to 50 ppm, so the
  terms would add free parameters and no information; a fainter target may differ, and one visit is not enough to say
  more. **A harmonic fit cannot see a narrow roll-angle bump, and Benz et al. (2009.11633) removed one from this very
  transit** (101 exposures in a narrow roll range with about 200 ppm excess scatter from scattered moonlight). Binning
  the out-of-transit scatter of that visit in 10 degree roll bins, with the flag cuts applied, does show one: the
  320 to 330 degree bin has 1.9 times the scatter of the visit (mean offset 261 ppm); 2 of 36 bins are above 1.5 times.
  The flags do not remove it (the Moon flag is 0 there). **So Firefly keeps exposures that the published analysis of this
  transit removed.** The 13 eclipse visits of KELT-11 show the same kind of bin (worst 1.3 to 2.6 times) but they carry
  signals of their own and were not studied. A roll-angle rule is not built because there is no published rule to
  copy; it is the first thing to add if CHEOPS fits disagree with the literature. The errors are photon noise only (160 ppm against 308 ppm scatter), which `error_scaling` (on) absorbs. Not
  done: the contamination by neighbours (2.6e-5 for KELT-11) is not subtracted. A single curve in a one-curve fit takes the
  `folded` mode that the config gives; **that has not been run for CHEOPS alone**.
- **Positions (the advisor's check, run for all 14 scoreboard planets, search only).** DACE's catalogue position is at a
  different epoch from NASA's: GJ 436 b is 18.7 arcsec from its NASA position and 55 Cnc e 8.3, GJ 3470 b 3.1,
  KELT-11 b 1.7, the rest under 1.5. The first cone (10 arcsec) would have missed GJ 436 b with only the message "no public
  CHEOPS light curves". The cone is now 60 arcsec around the NASA position, the nearest target is chosen (so a second star
  in the cone is not mixed in) and its distance is printed; Kepler and K2 use 22 arcsec (the nearest target of the
  mission's own provenance). DACE/MAST found: CHEOPS visits for GJ 436 b (9), 55 Cnc e (31), GJ 3470 b (1), WASP-18 b (57),
  KELT-11 b (14), WASP-4 b (8), WASP-127 b (9), WASP-39 b (1), WASP-43 b (41); none for TrES-2 b, TrES-3 b, Kepler-7 b,
  KOI-94 d, HAT-P-26 b. Kepler data: TrES-2 b, Kepler-7 b, KOI-94 d (0.0 to 0.3 arcsec); none of the 14 has K2 data. These
  counts are visits, not transits: most visits of a hot Jupiter are eclipses and phase curves (13 of KELT-11 b's 14).
  Those are the planets for the acceptance test; no fit has been run.
- Console: `dace-query` prints a `.dacerc` warning when it is imported, an INFO line per download and "Download done";
  all three are hidden (`quiet_dace`) and each visit is one tick of a `progress()` line, as for TESS. Checked on a live
  search, not on a full run.
- Filter files: found by reading them as TransitFit does (`read_csv(sep=None)`), a long comment as the header made the
  delimiter sniffer find three columns (pandas with `comment='#'` hid it). The header is now the TESS one and the sources
  are in `firefly/data/Filters/README.md`; a test reads every filter file the TransitFit way.
- Not built: a version bump (0.22.1 now; #40 and #42 also claim the next numbers).
- LDTk accepts both profiles (2026-12-13, 66 MB of spectra downloaded to a scratch cache): for the Kepler-7 host values the
  dry run printed (5933 K, log g 3.98, [Fe/H] 0.11) it gives quadratic u1, u2 = 0.519, 0.162 (+-0.007, 0.004) in the Kepler
  band and 0.523, 0.157 in the CHEOPS band. Sanity only: no published table was read to compare them with.
- **The first real fits (2026-12-13 and 14; one run each, nlive 800, 8 processes, the frozen snapshot, scored against the ADR 0023
  consensus targets with the baseline's own scoring):** both finished with no traceback.
  | | a/R\* (sigma from the target; baseline) | i | Rp/R\* | b | time |
  |---|---|---|---|---|---|
  | TrES-2 b, Kepler (34 of 340 long-cadence curves kept by `curve_sample` 0.1, 12,137 points, smeared over 81 sub-exposures) | 7.758 +- 0.022 (0.8; 0.1) | 83.742 +- 0.032 (0.35; 0.2) | 0.12754 +- 0.00028 (1.2; 0.3) | 0.85 | 172 min |
  | KELT-11 b, CHEOPS (one visit, 1 curve) | 5.39 +- 0.35 (1.3; 1.4) | 89.5 +- 2.4 (1.7; 2.2) | 0.04515 +- 0.0011 (**3.4**; 0.3) | 0.05 (target 0.40) | 9.6 min |
  **Read against the acceptance test, as written:** "no further from the published values than the baseline" is **not met** by TrES-2 b (each of the three is further from the consensus than its baseline, by 0.7, 0.2 and 0.9 sigma, all still within 1.2 sigma; the Kepler errors are about half the baseline's, so the same offset counts for more sigma) and not by KELT-11 b's depth (3.4 sigma, 12% shallower than the consensus 0.0512, against 0.3 sigma for the TESS baseline), while its a/R\* and i are closer than the baseline's. The condition for "wrong" (more than 3 sigma **and** a fitted jitter pinned at its limit) is met only in its first half. **Correction (2026-12-15, advisor review): the jitter is in the results, and it is not pinned.** TransitFit writes it as `escale`, one per curve, in `output_parameters/filter_N_parameters/filter_N_summary.csv` (and `_full_output.csv`), not in `Complete_results.csv` or `summary_output.csv`, which are the only two files this paragraph had looked at. KELT-11 b's CHEOPS curve has `escale` 9.1e-4 +- 1.7e-5 (914 ppm, against limits 1e-7 and 1e-2; the 925 ppm rms of the residuals), so **the "wrong" condition is not met**; TrES-2 b's 34 Kepler curves run from 1.8e-7 (a few at the lower limit, which only means no extra noise was needed) to 5.3e-4 (median 1.2e-5), none at the upper limit. Not checked: that every folded panel is at phase 0 (the fold-alignment files were not read), and whether the CHEOPS depth difference is the band, the single visit's systematics (roll-angle terms are left out, see above) or the evolved star's granulation. **Nothing here supports merging as it stands; the owner decides.**

**Investigation of KELT-11 b's CHEOPS depth (2026-12-15; one visit, `CH_PR300024_TG000101_V0300-DEFAULT`, 1,512 exposures, 13.9 hours; my own quick fits with batman on one core, geometry fixed, limb darkening from Firefly's fit, the pipeline's errors; no new Firefly run).** No code fault was found; four things explain most of the 3.4 sigma:
1. **The visit gives about 0.047 at the consensus geometry, not 0.0452.** With a/R\* 4.93 and i 85.3 fixed, Rp/R\* is 0.0461 (constant baseline), 0.0464 (linear), 0.0468 (quadratic); a cubic gives 0.0483 +- 0.0015. Firefly's own CHEOPS fit prefers a/R\* 5.39 and i 89.5 (b 0.05 instead of 0.40, with i known only to +-2.4 degrees from one visit), and a small b needs a smaller Rp/R\* for the same depth: 0.0452. **The geometry is not measured by this visit, so the depth is not either, beyond about 0.045 to 0.047.**
2. **The baseline order is not the cause.** The visit has 5.5 hours before the 7.0 hour transit and only 1.3 hours after it, which looked like a quadratic-baseline degeneracy, but the depth moves by 0.0007 between orders 0 and 2.
3. **A scattered-light bump is in the data, as the mission paper warned.** In roll angle 345 to 350 degrees 20 exposures sit at +1,592 ppm on average (330 to 360 degrees: 132 exposures, half of them in transit). Removing 330 to 360 degrees cuts the residual rms from 925 to 343 ppm, **but the depth moves only from 0.0464 to 0.0469 (linear) and 0.0468 to 0.0473 (quadratic)**: it dominates the error budget and not the depth. Out of transit the rms is 433 ppm against the quoted 161, 2.7 times (the literature's 1.2 to 1.3 times does not cover it).
4. **The target is tighter than the literature.** The consensus Rp/R\* is 0.0512 +- 0.0014 but the published values it came from span 0.04644 to 0.0519 (`consensus_2026-12-11.csv`), so **0.0465 to 0.047 sits at the low end of the published range**, and 3.4 sigma against the consensus error overstates it. A real chromatic difference between the CHEOPS and TESS bands, or the evolved host's granulation, are not excluded and not tested.
Not the cause: dilution (the file's contamination is 2.6e-5 of the flux, the smearing 1.4e-5) and the time system. What this does not settle: whether a rule that masks roll-angle ranges (the mission paper removed 101 exposures of this transit by hand) should be built; no published rule exists, so it would be Firefly's own choice and needs its own ADR.
- Tests: `tests/test_kepler.py`, 16 tests on two real FITS fixtures, the smearing and a real TransitFit folded fit; deliberate
  breaks of the code (reference time, quality mask, cadence choice, K2 filter, sub-step, header exposure, the lookup of a curve's
  filter, the worker wrapper, the exposure being switched off) were each caught. The checks of the independent time system:
  the dip of each fixture is within 15 minutes of the NASA archive ephemeris (2 and 8 minutes found).

## Second reading of the literature (2026-12-13, seven skimming agents and the advisor; `docs/literature-notes-2026-12-13.md`)
- **K2: the default product is contradicted.** Aigrain et al. (K2SC, arXiv:1603.09167): the PDC fluxes "typically contain significant residual systematics, indicating that the pdc correction alone is not
  sufficient for K2" (line 87); EVEREST (1607.00524) and K2SFF (1408.3853, tested on 6.5 days of data only) both report that transits are preserved. `mission='k2'` is now **experimental** and prints
  that warning (`K2_WARNING`). Reading EVEREST or K2SFF would change the reader (their flux is already detrended); not done, and no scoreboard planet has K2 data.
- **Kepler PDCSAP:** supported as a design goal ("preserving planet transits", Stumpe 2012) and not measured for long transits. **Retracted:** my earlier note that Kipping & Bakos found Kepler PDC "not recommended for
  scientific use"; their text (1006.5680, l. 113-116) says so of the DR5 release of 2010, before the PDC-MAP pipeline that the Stumpe and Smith 2012 papers describe, and their own correction (237 ppm rms) did no better than PDC (230.5 ppm).
- **Kepler quality mask:** `SAP_QUALITY == 0` dropped 9 of the 44 points of the Kepler-7 fixture; no paper read lists the bits. To do: tabulate which bits fire over all quarters and use a named bitmask like TESS's; EVEREST says thruster-fire points can be corrected, so `== 0` is likely stricter than needed. **Done 2026-12-25 (ADR 0082):** it costs 10% of the points, but keeping the harmless ones gains at most 1% of an error, and corrected cosmic rays are biased; `== 0` stays.
- **Long-cadence exposure and the time stamp:** Kipping supports integrating the model over the exposure (read). The duty cycle 0.92 is verified from the file header (DEADC, INT_TIME, NUM_FRM) and in no paper read; the barycentric time stamp is covered by no paper read (the ephemeris check against the archive is the only test).
- **CHEOPS:** the three apertures (22.5, 25 and 30 pixels, RINF, DEFAULT, RSUP) are confirmed (Maxted l. 887, Barros 2201.03328); why 25 is the default is not stated. The EVENT flag digits and "BJD_TIME is TT" are in no paper read (to cite: the pycheops source, whose docstring names the CHEOPS Observers Manual; not yet read). The response function: Benz 0.4 to 1.1 um, Maxted a mean wavelength of 787 +- 126 nm, Oddo (2301.08162) "about 581 nm" for CHEOPS: they disagree (different weightings), and the source of the pycheops table is not given.
- **CHEOPS noise:** Barros and Maxted both say the pipeline errors are underestimated by about 1.2 to 1.3 (so a per-curve noise term is supported); the 308 against 160 ppm of KELT-11 is far more than that and is mostly correlated stellar granulation (about 200 ppm per Benz), which a white jitter cannot absorb: its errors will be too small. **Roll angle:** Barros found a strong correlation in all the light curves of WASP-103 b, Garai none strong for KELT-7 b: a residual check against roll angle is needed before ignoring it.
- **Joint TESS and CHEOPS:** Garai (2506.20432) fit one shared geometry with separate Rp/R\* and quadratic limb darkening per band (CHEOPS u 0.319, 0.242; TESS 0.220, 0.212), which is what this ADR does. No paper read says whether limb darkening should be shared or free between bands.
- **Limb darkening uncertainty:** see ADR 0031, test H.

## Expected behaviour
`mission='kepler'` (or `'k2'`, `'cheops'`) fetches, splits epochs, and fits with `error_scaling` on. If a planet
has no data in that mission, the run says so and the other missions go ahead. Kepler and K2 curves are many
and short-cadence: `curve_sample` keeps at least one curve per filter.

## Verification
Planned: a small real-data fixture per mission with a README entry (source, licence, what was done, the paper),
tests of the filter file, quality masking, epoch splitting and the no-data and no-client messages, then mutation
checks. These are regression checks on parsing, not on the fit. The fit check against published values is the
acceptance test above and needs independent data; it has not been run.

## Correction 2026-12-15 (code review of main): short cadence has several files per quarter
The line above, "one file per quarter", was wrong for short cadence. MAST's Kepler-7 short-cadence tar (`kplr005780885_sc_Q000333333000000000.tar`, 75.5 MB, listed on 2026-12-15) holds **18 files, three monthly files for each of quarters 3 to 8**, all with the same `QUARTER` header (for example Q3: `...-2009291181958_slc.fits` 44550 rows, `...-2009322144938_slc.fits` 44100, `...-2009350160919_slc.fits` 38160). `KeplerMission.quarters()` keyed on the header quarter, so each file overwrote the last and `kepler_cadence='short'` kept **one month in three**, silently. Long cadence (one file per quarter) was not affected, and no short-cadence fit had been run. Fixed in 0.28.3: every file of a quarter is kept, by name, and `fetch` joins them in time order into one curve per quarter; two tests (several `_slc` members sharing a quarter; a fetch of three out-of-order months) fail on the old code. The "6 short cadence" in the live check above counts quarters, not files. Not run: a real `kepler_cadence='short'` fit.

## What would make this wrong
(1) a MAST or DACE product whose time system is not BJD(TDB) in the units assumed (check BKJD offset
2454833 and the CHEOPS BJD column against a published mid-time); (2) K2 systematics leaving a trend that the
low-order polynomial cannot remove; (3) the CHEOPS band differing from whatever file is used. None tested yet.

## Amendment (2026-12-23): the sub-exposures were spread too wide
**What is wrong** (found by ADR 0062's criterion 4). batman puts its `n` sub-exposures at `linspace(-exp_time/2, exp_time/2, n)`, both ends included (read in its source). Their mean is then the mean over a box that is too wide: its variance is (n+1)/(n-1) times that of the exposure. The factor chosen by `required_factor` was compared with a reference of 400 sub-exposures made in the same way, so the check could not see it for small `n`: it asked for more of them instead.
On a noiseless 30-minute curve a fit came back 0.4% off in Rp/R\* and 2.0% in a/R\*, at n = 101.

**Change:** batman is given `exp_time x (n-1)/n`. The sub-exposures are then the middles of `n` equal slices of the exposure, which is the midpoint rule. No paper is needed for this and none is cited.

**Acceptance test (written before the code):**
1. Against an integral made without batman's sub-exposures (the mean of an instantaneous model at 2,000 midpoints), the largest error of the smeared model of Kepler-7 b's and TrES-2 b's transits at 29.4 minutes is smaller with the change than without for every `n` of the ladder from 3, and at n = 11 at least 5 times smaller.
2. `required_factor` never asks for more sub-exposures than before.
3. The noiseless 30-minute curve of ADR 0062 gives Rp/R\* within 0.2% and a/R\* within 1%, which it failed before.
4. Fits without long exposures are the same (their code path is not touched: a factor of 1 passes nothing to batman).
5. Mutations of the width, in the model and in the choice of the factor, fail a test.

No fit is repeated: TrES-2 b's Kepler fit (ADR 0028) had a factor chosen so that the model's error was under half a point's noise, so a change is expected to be under its errors; that is not checked here.

**Results (2026-12-23).**
1. **Met.** Largest error against the integral, before and now, in ppm: at n = 11 63 and 2.3 for Kepler-7 b, 168 and 6.1 for TrES-2 b (27 times smaller); at n = 3 298 and 35, 758 and 99; smaller at every rung.
2. **Met, and fewer are needed:** for errors of 40, 80 and 300 ppm the factor is 5, 3 and 3 for Kepler-7 b (31, 21 and 7 before) and 7, 5 and 3 for TrES-2 b (81, 41 and 15). The old reference, made in the same way, was itself off, and the rungs were chosen to come near it.
3. **Met.** The noiseless 30-minute curve comes back with Rp/R\* 0.09% and a/R\* 0.4% from the truth, at n = 15.
4. **Met:** the code path without a long exposure is not touched.
5. **Met:** 5 mutations, all caught. One of them is of a second fault found by it: on leaving, `supersampled` put back whatever the module's name `batman` stood for at that moment, so a test's stand-in stayed in TransitFit and later smearing was silently off. Runs were not affected.

**What it means for the fits made before 0.52.1:** the error of the model was kept under half the noise of a point by taking more sub-exposures, except where the ladder ended at 101. TrES-2 b's and Kepler-7 b's fits were not repeated.
