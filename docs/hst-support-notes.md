# Notes: adding Hubble Space Telescope (HST) support

Status: **not implemented.** This records what was checked and the options, so the
question can be picked up later. Effort figures are estimates made during the JWST
work, not measurements.

## Question

How much work is it to fit HST transit data with Firefly, in the way `mission='jwst'`
and `mission=['tess', 'jwst']` work now?

## Short answer

- **Automatic HST (download from MAST and fit): large.** MAST does not provide HST
  light curves, so Firefly would have to build them.
- **User-supplied HST light curves: small.** Fit pre-reduced curves as one more
  TransitFit filter. This is the cheaper first step, and it also covers ground-based
  data.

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

- A bandpass entry per HST mode in the table in `firefly/missions/jwst.py` (the
  `_JWST_BANDPASS` list, which would become instrument-generic). For example WFC3/IR
  G141 is about 1075 to 1700 nm. These need to be checked against the instrument
  handbook before use.
- A search function and the plumbing to pass the filter through. TransitFit already
  handles several filters, and the multi-mission path in `_retrieval_multi` already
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
