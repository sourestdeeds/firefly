# Notes: adding Hubble Space Telescope (HST) support

Status: **not implemented.** This records what was checked and the options, so the
question can be picked up later. Effort figures are estimates, not measurements.

## Question

How much work is it to fit HST transit data with Firefly, in the way `mission='jwst'`
and `mission=['tess', 'jwst']` work now?

## Short answer (revised 2026-12-06, after the object-oriented rewrite)

Estimates are not measurements. Two steps, very different in size:

| Step | What it gives | Estimate |
|---|---|---|
| 1. Fit HST light curves the user supplies | Any reduced curve (HST, ground, other) as one more TransitFit filter | **1 to 2 days** |
| 2. HST systematics model from the TransitFit paper | A custom detrending per HST filter: ramp in each orbit, visit-long trend, scan-direction offset | **2 to 3 days** more, plus validation |
| 3. Automatic: MAST to light curve | Download the raw frames and reduce them (Iraclis) | **1 to 2 weeks** more, and a heavy dependency |

Steps 1 and 2 together are about a week and give a working HST fit for anyone who has
reduced curves. Step 3 is only worth doing if users want to start from MAST.

## What the rewrite changed
- A telescope is now one `Mission` subclass registered in `MISSIONS`
  (`firefly/missions/base.py`), and `FilterSet.add` registers its filter, so step 1 is
  a new class, not edits to the pipeline.
- `CurveSet.write_data_paths` writes a `Detrending` column that is always 0. Giving
  each mission its own detrending index is the main change step 2 needs.
- `FitConfig.detrending_list` and `detrending_limits` apply to every curve. HST needs
  its own entries (limits of [-10, 10] in the TransitFit example, against Firefly's
  [-1, 1] for multi-mission fits).
- `fit_ttv` is rejected for multi-mission fits. TransitFit's own HST example uses
  `allow_ttv=True` (one t0 per visit), so a joint fit with a shared ephemeris across
  2010s HST visits and later data needs an ADR on that (open question below).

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

## Step 3: Iraclis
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
- **Not checked:** the contents of the individual files. This table says what MAST
  lists, not what is inside each product.

So Firefly would have to create the light curves from per-exposure WFC3 spatial-scan
frames. That is a data reduction in its own right: extracting a spectrum or white-light
flux from each frame, joining the exposures into visits, and dealing with the HST
systematics described below.

## What would be easy

Roughly a day or two for a first version (estimate):

- A bandpass entry per HST mode (the table in `firefly/missions/jwst.py`, which would
  become instrument-generic, or a user-supplied band). For example WFC3/IR
  G141 is about 1075 to 1700 nm. These need to be checked against the instrument
  handbook before use.
- A search function and the plumbing to pass the filter through. TransitFit already
  handles several filters, and `MultiRetrieval` already
  treats each instrument mode as its own filter.
- Limb darkening: the LDTk stellar models should cover 0.3 to 1.7 micron, but this
  has not been tested.

## What is hard

Days to weeks (estimate):

1. **Building the light curves.** Either integrate a published reduction, such as
   Iraclis for WFC3 spatial scans (a heavy new dependency whose licence and
   maintenance would need checking), or write a simpler extraction. Both need
   validating.
2. **HST systematics.** HST visits typically show a ramp in each orbit and a slope
   across the visit, and the first orbit is often discarded. Firefly's `nth order`
   polynomial detrend does not provide these terms. How the TransitFit paper
   detrended its HST data has **not been checked**, and should be read before
   deciding.
3. **Validation.** Compare against published HST results before trusting any fit.
   Candidates: WASP-43 b (the published values collected in
   `docs/wasp43b-report.md`) and WASP-39 b (the literature table in
   `docs/jwst-fitting-research.md`). Published HST analyses of both
   planets exist but were not read for this note.

## Suggested route

1. **Bring-your-own light curves (small, about a day, estimate).** Add an option along
   the lines of:

   ```python
   firefly('wasp39b', mission=['tess', 'jwst'],
           extra_curves={'HST WFC3 G141': {'paths': [...], 'band_nm': (1075, 1700)}})
   ```

   Each entry becomes one more TransitFit filter, reusing the existing per-filter
   machinery (bandpass, limb darkening, one `rp` per filter, per-filter density plots).
   It also covers ground-based data, which the TransitFit paper targets. The user is
   responsible for the reduction, so the README should say so.
2. **Systematics options.** Let the user choose the detrending model per extra
   filter, as TransitFit supports a detrending index per curve.
3. **Automatic MAST to light curve (large).** Only if there is demand, and after
   reading how Iraclis or similar tools are used with TransitFit.

## Open questions

- Which HST modes matter most (WFC3/IR G141 for water, STIS for optical)?
- Should extra curves be allowed from any instrument, or only a fixed list?
- Does the joint-fit assumption (one ephemeris across missions) still hold across
  HST's 2010s baselines? The WASP-43 b paper fitted each dataset separately and
  combined the results, see `docs/jwst-fitting-research.md`.
- Time system: JWST curves use BJD_TDB, TESS curves use BJD_TDB, and HST products
  are usually in MJD (UTC) and would need converting.
