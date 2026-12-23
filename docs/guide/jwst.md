# JWST

The James Webb Space Telescope observes transits as time series with NIRISS, NIRCam, NIRSpec and MIRI, and its stage 3
products are hosted on MAST alongside TESS. Firefly fits the **white-light curve** of every public JWST time-series
observation of a target, alone or with TESS.

```python
from firefly import firefly

firefly('wasp39b', mission='jwst')                                       # JWST only
firefly('wasp39b', mission=['tess', 'jwst'])                             # TESS and JWST in one fit
firefly('wasp39b', mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
```

The host star is found on MAST by its position, moved to the date of each observation, and by its name, so data that the observers filed under another name (BD+01-316 for WASP-76) are found too
([ADR 0056](../adr/0056-find-a-star-by-position.md)). Without `jwst_instruments` every public observation with a known bandpass is used. Each instrument mode is passed to
TransitFit as its own filter, with a boxcar bandpass in nm for the limb-darkening coefficients, so that P, t0, a and
the inclination are shared across all of the data while Rp/R\* and the limb-darkening coefficients are fitted per filter.

```{warning}
**JWST support is experimental.** It is suitable for checking geometry, ephemerides and broadband depths, not for
precision transit depths or transmission spectra. Only WASP-39 b has been checked in detail, with NIRISS.
```

## What the run prints

Real output from the TESS + NIRISS call above (the last line of the three):

```
Target search chose WASP-39 b.

Priors generated from the NASA Archive for WASP-39 b (TIC 181949561).

Searching MAST for WASP-39 b (TIC 181949561).

Query from MAST returned 2 data products for WASP-39 b (TIC 181949561).

+-------------------------------------------------+-----------+-----------+--------+-----------+
| Product                                         |    TIC ID |   Cadence | HLSP   | Mission   |
|-------------------------------------------------+-----------+-----------+--------+-----------|
| tess2022112184951-s0051-0000000181949561-0223-s | 181949561 |       120 | SPOC   | TESS      |
| tess2025099153000-s0091-0000000181949561-0288-s | 181949561 |       120 | SPOC   | TESS      |
+-------------------------------------------------+-----------+-----------+--------+-----------+

Searching MAST for JWST observations of WASP-39 b.

Query from MAST returned 1 JWST data products for WASP-39 b.

+----------------------------------------------------+----------+--------------+---------------+------------+-----------+
| Product                                            | Target   | Instrument   | Filters       |   Proposal | Mission   |
|----------------------------------------------------+----------+--------------+---------------+------------+-----------|
| jw01366-o001_t001_niriss_clear-gr700xd-substrip256 | WASP-39  | NIRISS/SOSS  | CLEAR;GR700XD |       1366 | JWST      |
+----------------------------------------------------+----------+--------------+---------------+------------+-----------+

A total of 9 lightcurves across 2 filter(s): ['TESS', 'JWST NIRISS/SOSS CLEAR;GR700XD']
Constrained the P prior to sigma = 3.40e-06 d (archive uncertainty).
Moved the t0 prior from 2455342.9691 to 2460314.7597 (1226 epochs) to sit on the data.
```

(This output was recorded with an earlier version, before the ephemeris source lines of 0.24 were added; a current run
prints those as in the [first fit](../first-fit.md).)

## What is different from a TESS-only fit

| | JWST-containing fits |
|---|---|
| Curves | The stage 3 `_whtlt` white-light product, divided by its median first; where it is unusable, one [summed from the spectra](#curves-summed-from-the-spectra) |
| Detrending limits | `[[-1, 1]]` (TESS alone: `[[-1000, 1000]]`), because the curves are normalised to 1 |
| `error_scaling` | On: a fitted jitter per curve, added in quadrature as a fraction of the flux, with limits `[1e-7, 1e-2]` |
| `ldtk_uncertainty_multiplier` | 10: the limb-darkening uncertainty is inflated. The TransitFit paper uses 10 for all five of its systems, TESS and ground-based ones included; to apply it only to fits with JWST or HST is Firefly's choice |
| Eccentricity | A circular orbit is fixed when the NASA eccentricity is under 2.45 times its error ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)); `fit_eccentricity` overrides |
| Period prior | Narrowed to the archive uncertainty (fixed if there is none); t0 moved to the epoch nearest the data |
| Folded fit | If no filter has three curves (for example one visit per instrument mode) the period cannot be measured from a fold, so every curve is fitted together (`fitting_mode='all'`) and the run says so |

## Curves summed from the spectra

MAST's white-light flux is the plain sum of the spectra over all wavelengths. For NIRSpec detector NRS1 a few channels at the red end, where there is almost no light, are larger than the rest of the sum, and
the curve is noise: this was so in every G395M and in nearly every G395H observation read on 2026-12-22. Firefly then sums the stage 3 spectra (`_x1dints`) itself and leaves those channels out
([ADR 0061](../adr/0061-white-light-from-the-spectra.md)). A channel is left out if it has no value in more than a tenth of the integrations, no positive median, or more than 5 times the scatter that is typical of the channels; single
samples more than 10 times their channel's scatter from the rest are left out too. Neither depends on where the transit is. A run says what it did:

```
jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048: NRS1 white-light flux summed from the spectra, MAST's own being unusable: 1236 channels, 28 left out, 2725 to 3716 nm, errors as the pipeline states them.
jw01281-o002_t001_nirspec_f290lp-g395m-s1600a1-sub2048: NRS1 white-light flux summed from the spectra, MAST's own being unusable: 1264 channels, 6 left out, 2900 to 5200 nm, errors as the pipeline states them.
```

- **G395H becomes two filters**, NRS1 (2725 to 3716 nm, from the spectra) and NRS2 (3829 to 5172 nm, MAST's curve), as Alderson et al. (arXiv:2211.10488) fit it, "to account for differing systematics across the two detectors". G395M stays one filter.
- The flux errors of such a curve are those the JWST pipeline states, if the curve scatters by 0.9 to 2 times as much; otherwise they are estimated from the scatter, as for MAST's curves.
- The files are 0.1 to 1 GB or more. About a sixth is read, straight into memory, which took half a minute to three minutes for each of 24 observations; only the light curve is written to disk.
- It is done only where MAST's curve is unusable, and not for PRISM and MIRI: the depth of the one PRISM curve compared was 1.7% from that of MAST's (which has outliers that ours has not), and MIRI could not be compared.

## What a WASP-39 b fit gives

Fitting the same target in each mode with the same `nlive` (800) gave consistent parameters. These are the runs of 2026-12-20 with Firefly 0.35.0
(one run each, `nprocs=8`, `jwst_instruments=['NIRISS']`; JWST 45 minutes, TESS 61, joint 82, with other jobs on the machine):

| Mission | a/R\* | inclination (deg) | Rp/R\* |
|---|---|---|---|
| TESS | 11.53 ± 0.30 | 87.90 ± 0.34 | 0.1417 ± 0.0010 |
| JWST (NIRISS) | 11.441 ± 0.033 | 87.781 ± 0.039 | 0.14496 ± 0.00020 |
| TESS + JWST | 11.418 ± 0.033 | 87.752 ± 0.038 | 0.14327 ± 0.00045 (TESS), 0.14506 ± 0.00020 (JWST) |

(The earlier runs, with Firefly 0.1x, gave a/R\* 11.38, 11.45 and 11.42 for the three modes.)

For comparison, published values for WASP-39 b include a/R\* 11.37, inclination 87.75° and Rp/R\* 0.1457 (Maciejewski et
al. 2016, arXiv:1603.03268); a/R\* 11.5, 87.83° and 0.1446 (Kirk et al. 2019, arXiv:1908.02358); and, for the NIRISS
white-light curve fitted with six pipelines, a/R\* 11.37 to 11.42 and Rp/R\* 0.1451 to 0.1460 (Feinstein et al. 2023,
arXiv:2211.10493). Rp/R\* depends on wavelength, so it is only comparable between similar bands. **The table shows that
the modes agree with each other and sit within the spread of published values. It does not validate the fit**, and the
uncertainties are probably still too small to quote.

The same three modes for WASP-43 b (a 10% sample of 138 TESS transits and the MIRI LRS white-light curve of programme
1366, `nlive=800`):

| Mission | a/R\* | inclination (deg) | Rp/R\* |
|---|---|---|---|
| TESS | 4.772 ± 0.045 | 81.84 ± 0.18 | 0.1581 |
| JWST (MIRI) | 4.894 ± 0.035 | 82.29 ± 0.14 | 0.1572 |
| TESS + JWST | 4.857 ± 0.027 | 82.14 ± 0.11 | 0.1578 (TESS), 0.1574 (MIRI) |

The SPEARNET analysis of WASP-43 b (A-thano et al., arXiv:2604.05907) finds a/R\* 4.83 and inclination 82.03° from TESS,
4.839 and 82.04° from JWST, and a weighted mean over its four datasets of 4.845 and 82.12°; Gillon et al. (2012,
arXiv:1201.2789) find 4.918 and 82.33°. The joint fit agrees with the paper's weighted mean. The full comparison is in
[the WASP-43 b report](../wasp43b-report.md).

## Plots

Folded and density plots are written for every filter (`firefly/plots/density/WASP-39 b filter_1.png`), with filter 0 the
first mission in the list. Each filter is plotted and measured on its own and they are never pooled. These are from the runs above (Firefly 0.35.0).

TESS only, `firefly('wasp39b')` (8 transits, 2 sectors):

![The density plot of WASP-39 b from TESS](../images/density_tess.webp)

JWST NIRISS only, `firefly('wasp39b', mission='jwst', jwst_instruments=['NIRISS'])`. The residuals show structure near the ingress and the egress: the model has
a polynomial baseline and approximate limb darkening only (see the limits below):

![The density plot of WASP-39 b from JWST NIRISS](../images/density_jwst.webp)

TESS and JWST together, `firefly('wasp39b', mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])`, which gives one plot per filter. Filter 0 is TESS:

![The density plot of WASP-39 b, TESS filter of the joint fit](../images/density_tess_jwst_filter_0_tess.webp)

and filter 1 is JWST:

![The density plot of WASP-39 b, JWST filter of the joint fit](../images/density_tess_jwst_filter_1_jwst.webp)

## Known limits

The [limitations page](../limitations.md) has the full list. The ones that matter most for a JWST fit:

- **Fitting TESS and JWST together in one TransitFit run is Firefly's own extension.** The SPEARNET WASP-43 b paper
  fitted each mission separately and combined the results. A joint fit with shared orbital parameters has a published
  precedent with another code: Carter et al. (arXiv:2407.13893) fitted seven JWST white-light curves, six NGTS curves,
  one TESS light curve and radial velocities in one dynesty run. Compare a joint fit with `mission='tess'` and
  `mission='jwst'` runs of the same planet.
- A single ephemeris is assumed across all missions, which can be years apart. The TransitFit paper warns that this is
  inaccurate if transit timing variations are present. `fit_ttv` is not supported with JWST.
- The uncertainties are probably still too small: the flux error starts as one constant estimated from the point-to-point
  scatter, because MAST does not provide one with its white-light curves. Red noise is not modelled.
- Only a polynomial baseline is fitted. Published JWST analyses usually also trim the initial ramp and model tilt events
  or decorrelate against the detector position. **A mirror tilt during a visit leaves a step that no polynomial follows:** the G395H visit of
  WASP-39 b (programme 1366) has one of 0.4 to 0.5% in mid-transit, which its published analysis corrects (Alderson et al., arXiv:2211.10488)
  and Firefly does not. The orbit of the joint fit came out as published, but the depths of G395H cannot be trusted there. Look at the
  plot of each filter; the [verdict](../reference/outputs.md) names it only as correlated noise.
- Only white-light curves are fitted, not the spectroscopic channels. The fitness of MAST's stage 3 product for science use is not documented.
- If the spectra of a NIRSpec G395H observation cannot be read, it is fitted from its red detector alone (NRS2, 3829 to 5172 nm), and the run says so.
- The bandpasses for limb darkening are approximate boxcars (`_JWST_BANDPASS` in `firefly/missions/jwst.py`); published
  analyses warn that fixed theoretical coefficients can bias depths. Observations of a mode with no known bandpass are
  skipped, as are those still within their proprietary period. MIRI has been fitted for WASP-43 b only (the table above).
- Fits with many curves have many parameters. The dynesty documentation suggests about 10 live points per dimension for slice
  sampling; with `nlive=50` the TESS and joint fits landed at the wrong phase, while the 5-parameter JWST-only fit gave
  the same answer at 50 and 400.

The literature check behind these notes is in [the JWST research note](../jwst-fitting-research.md).
