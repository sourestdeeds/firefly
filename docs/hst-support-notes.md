# Notes: adding Hubble Space Telescope (HST) support

Status (2026-12-15): **implemented** as `mission='hst'` (ADR 0032, building on ADRs 0011, 0012 and 0014). This file
now keeps what was learned along the way: how HST data sits on MAST, the Iraclis spike and what the TransitFit
authors did. The plan below is history; the live plan is `docs/roadmap.md`. Effort figures were estimates.

## Question

How much work is it to fit HST transit data with Firefly, in the way `mission='jwst'`
and `mission=['tess', 'jwst']` work now?

## The plan as it stood on 2026-12-07 (history; all four steps are since done, ADR 0032)

Estimates are not measurements. What is done, and what is left for a working HST fit:

| Piece | State |
|---|---|
| Fit reduced curves from any source (`mission='external'`, ADR 0009) | **Done**, merged in #21 (0.12.0). `time_system` is required, filter profiles need a unit, pre-detrended curves use TransitFit's `['off']` model |
| A per-mission detrending model and limits | **Done** as plumbing (`Mission.extra_detrending`, `curve_info`); only `'off'` uses it so far |
| Reducing a WFC3 visit | **Spiked**: Iraclis 1.5.4 reduces `iccz30` in 3.6 minutes with the network blocked, giving BJD_TDB times and each exposure's scan direction. Needs a contained route and a licence answer before it can be a dependency |
| Real-data fixture and prototype of the systematics model | **Done**: `tests/fixtures/wfc3_visit/` and `test_eq_29_removes_the_ramps_from_the_out_of_transit_data` (factor 9.7 on the out-of-transit scatter, reverse scans 0.22% higher) |
| **1. The HST systematics model (Eq. 29) as a TransitFit detrending model** | **Done** (ADR 0011, 0.14.0). Validated on the three WASP-43 b primary-transit visits reduced with Iraclis: depth agrees with the paper and Kreidberg et al., a/R* and i are lower (4.53 against 4.95) |
| **2. How HST visits share an ephemeris with other data** | **Decided twice**: first HST was fitted alone (ADR 0011); superseded by ADR 0014, which lets HST join other missions with the shared ephemeris every multi-mission fit uses and a warning when the period prior can move a visit by a quarter of a transit |
| 3. Automatic MAST to light curve | **Done** (ADR 0012, 0.15.0): `reduce_hst` drives the user's own Iraclis in a contained subprocess, so the licence question does not block it |
| 4. HST as a mission | **Built, acceptance test pending** (ADR 0032): `mission='hst'` finds, reduces (Iraclis in process since 0.24) and caches the visits, and owns the Eq. 29 model; WFC3 is no longer an external entry |

Steps 1 and 2 are done: a working HST fit from curves the user supplies. The reduction for
the validation used Iraclis 1.5.4 from PyPI in a fresh Python 3.12 environment, with the
network blocked, on visits downloaded from MAST (`_raw` files for the spectra and `_flt`
for the four direct images). Step 3 is only worth doing if users want to start from MAST.

### Step 1: the systematics model
- Eq. 29 of Hayes et al. (arXiv:2103.12139, Sec. 3.4): F_sys = (S + v1 t_visit + v2 t_visit^2)(1 - exp(-a t_orb - b)),
  S 1 for forward scans and s for reverse. A picklable callable (not a closure over module
  globals, as upstream's `hst.py` is), tested with `nprocs>1` under macOS spawn.
- Visit starts and orbit breaks from time gaps; the first orbit of each visit and the first
  exposure of each orbit are dropped; the scan direction comes from the data. That needs a
  scan-direction column option in the external-curves reader, and the model reading it.
- A custom detrending model, with the five coefficients mapped from one [-1, 1] pair because
  TransitFit rejects a pair each (ADR 0011), using the plumbing above. Fixed-P and `allow_ttv` interactions
  are step 2.
- Tests: synthetic ramps injected into a known transit, parameters recovered; then the real
  `iccz30` fixture. Validation: reduce all three WASP-43 b transit visits of programme
  13467 (`iccz30`, `iccz31`, `iccz32`, about 4 minutes and 200 MB each) and compare the
  white-light fit with the paper's WASP-43 b WFC3 fit (its Table 6, read 2026-12-07: P 0.81348,
  t0 2456601.0272, Rp/R* 0.15764, a/R* 4.951, i 82.44; six visits from Kreidberg et al. 2014,
  band 1.135 to 1.158 micron, 469 points; their curves are not public).

### Step 2: the ephemeris
HST visits are years from TESS and JWST. Upstream's HST example fits a separate t0 per visit
(`allow_ttv=True`), and Firefly rejects `fit_ttv` for multi-mission fits. The WASP-43 b
paper (arXiv:2604.05907) fitted its datasets separately. The ADR has to choose between a
shared ephemeris, per-visit times, or separate fits, with the fold-alignment lesson of
ADR 0010 in mind (a shared period that nothing measures bends the geometry).

## What the TransitFit authors did with HST
Read 2026-12-06 from the paper (Hayes et al., arXiv:2103.12139, MNRAS 527, 4936;
text extracted from the PDF) and the upstream repository
(`github.com/SPEARNET/TransitFit`, file `hst.py`):
- **Systematics model** (paper Sec. 3.4, Eq. 29): the observed flux is the signal times
  (S + v1 t_visit + v2 t_visit^2)(1 - exp(-a t_orb - b)), where S is 1 for forward
  scans and s for reverse scans, t_visit the time since the visit began and t_orb the
  time since the orbit began. It follows Kreidberg et al. 2018; the quadratic term and
  the normalisation differ from Kreidberg et al. 2014. The first orbit of each visit and
  the first exposure of each orbit are dropped before fitting.
- **Implementation:** TransitFit takes it as a custom detrending function. Upstream's
  `hst.py` is a worked example: visit start times are a hand-written array, orbit
  boundaries are found from gaps larger than two cadences, and the scan direction is
  assumed to alternate. The coefficients are fitted together with the transit
  (folded mode, coupled limb darkening, `allow_ttv=True` in the example, limits
  [-10, 10]). It is an example script, not a library function.
- **Where the light curves come from:** WASP-43 b: Kreidberg et al. (programme 13467),
  acknowledged in the paper as supplied by them. WASP-96 b: HST WFC3 G141 and G102
  extracted with Iraclis, 38 curves, with 88 JWST curves, and the same custom function.
  The paper's data link carries the WASP-127 b data and the WASP-96 b spectrum only, so
  **the WASP-43 b HST curves are not available there**. HST observations are public on
  MAST.
- **Not found:** how the HST visits were combined with an ephemeris across years, and any
  published number we could compare a Firefly HST fit against without our own reduction.

## Spike results (2026-12-07)

Iraclis 1.5.4 was installed in its own environment and one WASP-43 b transit visit
(programme 13467, visit `iccz30`, 75 G141 exposures; the programme's three primary
transits are `iccz30`, `iccz31` and `iccz32`) was reduced. Extraction only, no fitting.

**It works on the current stack.** Python 3.11, numpy 2.4: a 200 MB download (75 raw
spectroscopic frames and 4 direct-image FLT files), 3.6 minutes to reduce. The output
(`results/extracted_light_curves.pickle`, a dict) holds, per exposure:
- `bjd_tdb_array`: times already in **BJD_TDB**;
- `spectrum_direction_array`: the **scan direction** (+1 or -1; 39 and 36 here), which
  Eq. 29's S term needs, so the alternation assumption in upstream's `hst.py` is not
  needed;
- the white light curve (`white`: flux, error, 11000 to 16500 angstrom) and 25
  spectral bins.
The white light curve shows the systematics the paper describes: a ramp in each of
four orbits, a 0.2% offset between scan directions and a transit about 2.5% deep.
The extraction was not compared with a published light curve.

**But it cannot be an ordinary dependency.** Its dependency `pylightcurve` (4.0.4):
- downloads databases (`hstwfc3.pickle`, `__databases__.pickle` and others) from
  Dropbox links at import and loads them with `pickle.load`;
- when a download fails, retries with `ssl.CERT_NONE`, which turns certificate
  verification off (`pylightcurve/processes/files.py`). That breaks the rule in
  `CLAUDE.md` never to disable certificate verification;
- wrote 479 MB to `~/.iraclis` and 164 MB to `~/.pylightcurve4` in the home folder.
The pickles that were loaded were inspected without executing them and contain no
code-executing opcodes (no GLOBAL, REDUCE, INST, OBJ, NEWOBJ or BUILD), so they are
plain data. That is a check of those files on that day, not a guarantee.

**Licence:** the `LICENSE` file is Creative Commons Attribution 4.0 (copyright
Angelos Tsiaras, 2018 to 2021); the package metadata also carries a GPL v3 classifier.
Those do not agree, and CC BY is not a software licence in the usual sense, so ask the
authors before depending on or redistributing it.

**A contained way to run it worked here:** with `HTTP_PROXY` and `HTTPS_PROXY` pointed
at a dead port, so no connection of any kind could be made, the reduction still ran,
because the calibration data was already on disk. Only one download was attempted and
it failed harmlessly. So a route would be: Firefly fetches the calibration files itself
over verified TLS, checks them (a pickle opcode allow-list, hashes), and runs Iraclis in
a subprocess with the network blocked. That is for the ADR of the automatic-HST step
to decide; it needs a pinned list of those files, and the question of who maintains
the Dropbox copies.

**Superseded 2026-12-13 (ADR 0012, revision):** Firefly now runs on the owner's own machine, so Iraclis is a
dependency and runs in the same process with its own downloader; the contained route above, the
allow-list and the hashes were removed.

**Not done:** the white-light fit, the spectral bins, the other two transit visits, and
any comparison with Kreidberg et al. or the TransitFit paper's WASP-43 b values.

## Step 3: Iraclis (checked before the spike)
The reduction used in the paper. Checked 2026-12-06 (GitHub and PyPI metadata only,
nothing installed or run):
- `pip install iraclis`, version 1.5.4; last commit Nov 2024; the licence is listed as
  "Other" and needs reading before it becomes a dependency.
- Requires `pylightcurve>=4.0.0`, `emcee`, `scikit-learn`, `scipy`, `astropy`, `docopt`.
- Input: all the raw spectroscopic frames and the direct (FLT) image of a visit from
  MAST, kept together in one folder. For WASP-43 b MAST lists 1226 WFC3/IR images; that is
  gigabytes per planet and a long reduction per visit. Its own fit is separate from
  TransitFit's, so what it hands to Firefly would be its white-light or binned curves.
- Open: whether it still runs on current numpy and pandas, how long a visit takes, and
  how its times are defined (it is not known here whether they are BJD_TDB).

## Why HST is harder than JWST

JWST support was quick because MAST publishes a ready-made white-light curve
(`*_whtlt.ecsv`) for each stage 3 time-series observation. For HST there is nothing
equivalent that we found.

A MAST query (`astroquery.mast`, `obs_collection='HST'`, target name wildcard) gave:

| Target | WFC3/IR image | WFC3/IR spectrum | Other |
|---|---|---|---|
| WASP-43 | 1226 (calib level 2), 47 (level 3) | 1226 (level 3) | STIS/CCD, STIS/NUV-MAMA, COS, WFC3/UVIS |
| WASP-39 | 138 (level 2), 6 (level 3) | 138 (level 3) | STIS/CCD, WFC3/UVIS |

- Each `obs_id` is a single exposure (for example `icczb8wqq`), not a visit.
- An HLSP query for WASP-43 returned one product, a MUSCLES spectrum. No HLSP light
  curves were found.
- Programme 13467 for WASP-43 b has 2,497 observations; its 15 G141 visits group by the
  first six characters of the `obs_id` (for example `iccz30`, 75 exposures). The three
  primary transits are `iccz30`, `iccz31`, `iccz32`; the others are phase-curve visits.

So Firefly would have to create the light curves from per-exposure WFC3 spatial-scan
frames: extracting the flux from each frame, joining the exposures into visits, and dealing
with the HST systematics modelled in step 1.

## Open questions

- Which HST modes matter most (WFC3/IR G141 for water, STIS for optical)? Only G141 is
  planned.
- Whether to fit binned spectra as well as the white-light curve. The spike extracted 25
  spectral bins; nothing uses them yet.
- The shared-ephemeris question (step 2).
- Whether the Iraclis authors will clarify its licence, and whether a contained subprocess
  is acceptable (step 3).
- Time system: Iraclis gives BJD_TDB; other HST products are usually MJD (UTC) and would be
  refused by `ExternalMission` until converted (it accepts only BJD_TDB).
