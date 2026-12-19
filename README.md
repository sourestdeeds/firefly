# 🛰 **Firefly**
### A target selector for use with TransitFit to fit TESS lightcurves.

The focus of this investigation is Transit Photometry, which was first suggested as a
method of exoplanet discovery by Struve (1952), and expanded upon by Rosenblatt
(1971). HD 209458 b was the first to be found via the transit method (Charbonneau
et al., 2000), which was previously confirmed via Radial Velocity measurements (Mazeh
et al., 2000). Combined detections such as these allow both the minimum planet mass
and radius to be measured, which can then be compared with planetary evolution
predictions (Guillot, 2005; Baraffe et al., 2008) to infer the majority of planetary
ephemera. For this reason, confirmed exoplanets detected via multiple detection
methods, provide a more complete and accurate constraints on the parameters.

The Transiting Exoplanet Survey Satellite (Ricker et al., 2014) (TESS) is an all-sky
transit survey, whose primary goal is to detect Earth-sized planets orbiting bright stars,
allowing follow-up observations to determine planet masses and atmospheric
compositions. TESS has an 85% sky coverage, of which each sector is continuously
observed for 4 weeks. For higher ecliptic lattitudes, the sectors overlap creating
photometric time series for durations up to a year. The upper and lower ecliptic poles
are called the continuous viewing zones (CVZ), and are constantly
observed in a yearly rotation between the two poles regardless of sector. Such
multi-sector photometry allows for a steady stream of transits to be observed, which
lends itself well to probe for transit timing variations (TTV’s). Increasing the accuracy
of known parameters through the use of lightcurve fitting programs also benefits from a
consistent single source of observations, as the systematic variance between sectors is
minimal. TESS aims for 50 ppm photometric precision on stars with a TESS magnitude
of 9-15.

In this work, I make use of a novel transit fitting program, TransitFit (Hayes et al.,
2021a), which is capable of using information about the host and planet parameters,
alongside the observation filters to couple stellar limb-darkening coefficients across
wavelengths. It was primarily designed for use with transmission spectroscopy studies,
and employs transit observations at various wavelengths from different telescopes to
simultaneously fit transit parameters using nested sampling retrieval.

<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/console_wasp43b.gif" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result">
</p>
<p align="center"><sub>A real run of <code>firefly('wasp43b', curve_sample=0.25, seed=43, nlive=500, nprocs=2)</code> (a quarter of the curves, 500 live points and two processes so that it is quick), recorded in a terminal. The two typed lines are drawn; everything under them is the recorded output, with the waits (downloads, the sampler) sped up: an hour in 23 seconds. The recording is two takes of the command joined where sampling starts (<a href="validation/console_gif/README.md">how it was made</a>).</sub></p>

<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_star_planet_wasp43b.webp#center">
</p>
<p align="center"><sub>WASP-43 b, TESS (138 transits). The star and planet inset (fitted Rp/R*, b and orbit, archive sizes, an estimated class) is described in <a href="docs/adr/0036-star-and-planet-figure.md">ADR 0036</a>.</sub></p>

#### Installation
Firefly uses [TransitFit](https://github.com/SPEARNET/TransitFit) from a fork of SPEARNET's
repository, pinned to a commit (their code plus one fix to how folded fits combine the period and
t0, ADR 0022), because the TransitFit release on PyPI is no longer maintained. Install Firefly from a clone; this needs `git` and Python 3.10 or newer.
```bash
git clone https://github.com/sourestdeeds/firefly.git
cd firefly
pip install .
```
The `firefly-tess` package on PyPI is not built from this configuration and still
depends on the PyPI TransitFit.

#### Dependencies
Declared in `pyproject.toml`.

- Targets passed are corrected for basic user input. 'wasp43b' is
interpreted as 'WASP-43 b'. List must be of the form given in the example below.
- Initial checks for targets from the exoplanet archive are then taken to ascertain 
whether the prior data extracted has entries in all columns. If there are missing
entries for a given target in the list, the user will be asked whether to proceed.
- All available split curves are fitted with TransitFit, then the results
are then zipped up and time stamped. Optionally sends an email upon an error or 
full completion of a target.

Background tasks for feeding data to TransitFit include:
- Set the filter path to the TESS Filter.
- Download the EU/NASA/ORG/OEC/ExoClock exoplanet archive data when the cached copy is over 7 days old (checks the file age).
- Download MAST lightcurve data for target TESS Sectors.
- Split the lightcurves into seperate transits or epochs.
- Create the data paths to each seperate epoch.
- Run TransitFit.
- Delete all downloaded data and inputs.
- Zip up and timestamp the output.


```python
from firefly import firefly

firefly('wasp43b')
```
```python
Target: WASP-43 b.

Priors generated from the NASA Archive for WASP-43 b (TIC 36734222).

+-------------+----------------+--------------+---------------+----------+
| Parameter   | Distribution   |      Input A |       Input B |   Filter |
|-------------+----------------+--------------+---------------+----------|
| P           | gaussian       |   0.81347406 | 0.00081347406 |          |
| t0          | gaussian       | 2457650.4091 |         0.007 |          |
| a           | gaussian       |       0.0142 |       0.00284 |          |
| inc         | gaussian       |         82.6 |         16.52 |          |
| w           | fixed          |           90 |               |          |
| ecc         | fixed          |            0 |               |          |
| rp          | uniform        |  0.079641081 |    0.23892324 |        0 |
| t14         |                |       69.552 |               |          |
| host_T      |                |         4400 |           220 |          |
| host_z      |                |        -0.05 |          0.17 |          |
| host_r      |                |          0.6 |          0.03 |          |
| host_logg   |                |         4.65 |        0.2325 |          |
+-------------+----------------+--------------+---------------+----------+
a = 0.0142 AU is a/R* = 5.09 for a host radius of 0.6 solar radii.
Ephemeris from ExoClock (Kokori et al. 2025, arXiv:2511.14407): P = 0.81347406 +- 1.4e-08 d, T0 = 2457650.40909 +- 2.7e-05.
MAST: 5 TESS light curves for WASP-43 b (TIC 36734222), 120 s cadence, SPOC, sectors 9, 35, 62, 89, 100.
+-------------------------------------------------+----------+-----------+--------+-----------+
| Product                                         |   TIC ID |   Cadence | HLSP   | Mission   |
|-------------------------------------------------+----------+-----------+--------+-----------|
| tess2019058134432-s0009-0000000036734222-0139-s | 36734222 |       120 | SPOC   | TESS      |
| tess2021039152502-s0035-0000000036734222-0205-s | 36734222 |       120 | SPOC   | TESS      |
| tess2023043185947-s0062-0000000036734222-0254-s | 36734222 |       120 | SPOC   | TESS      |
| tess2025042113628-s0089-0000000036734222-0286-s | 36734222 |       120 | SPOC   | TESS      |
| tess2026033082000-s0100-0000000036734222-0302-s | 36734222 |       120 | SPOC   | TESS      |
+-------------------------------------------------+----------+-----------+--------+-----------+
Quality mask 'default': removed 7897 of 94510 cadences (8.4%) in 5 files (from 2.7% in sector 62 to 21.3% in sector 35).

Splitting up the lightcurves into separate epochs:
Window: +-2.9 h (0.15 of the orbit) around each transit, not +-7.0 h: a longer one would hold the secondary eclipse and the phase curve.
Cut 145 epochs from 5 files: kept 138, discarded 7 with no data within 0.25 x T14 of a predicted transit (sector 9: epochs 13, 29; sector 35: epochs 19; sector 62: epochs 30; sector 89: epochs 33; sector 100: epochs 7, 30).
Light curves: 138 generated, all used.

NASA predicts the transit 6.0 min from ExoClock at the data (0.1 sigma, errors inflated): ExoClock kept.
Ephemeris priors: P sigma 1.00e-07 d (ExoClock uncertainty x2.05, as measured in ADR 0025); t0 moved 2875 epochs from 2457650.4091 to 2459989.1470 to sit on the data.
Ephemeris from the data (138 of 138 curves): P = 0.81347405 +- 1.8e-08 d (archive 0.81347406), T0 = 2459963.92925 +- 2.0e-05.
Gaussian priors on P and t0 set at the data ephemeris: sigma 1.0e-07 d and 1.0e-04 d (5 x its errors, with a floor).
```
# Examples

`examples/` has one script for each mode and mission: TESS, TESS with timing variations, JWST,
TESS and JWST together, your own ground curves, HST WFC3, the SPEARNET archive and curves, and
every kind of data in one fit. Each says what it downloads, where its output goes and what a
good result looks like; see `examples/README.md`.

# Console output

In a terminal a run draws a rule between its stages (priors, light curves, fitting, results), colours its text by what
a line is (a note in cyan, a check in green, a warning in amber) and keeps one status line at the bottom with a firefly
that flashes at random, wandering, while Firefly works; the line says what it is doing and how far it is. The run ends with the
fit beside the archive's values (Rp/R\*, a/R\*, the inclination, b and P), a difference coloured only where the archive gives an
error for that value. In a log file or a pipe none of the colour or the firefly is written, so the output is plain text.
`NO_COLOR=1` or `FIREFLY_PLAIN=1` turns them off in a terminal too, and `FIREFLY_THEME=light` gives the firefly an amber
colour that shows on a light background (and `dark` the green one; with neither, the `COLORFGBG` hint some terminals set is used, else dark).

TransitFit's own progress messages ("Extracting results dict", "Quicksaving ...") are kept in `firefly/<planet>/transitfit.log`
and not shown. With `nprocs` above 1 each worker process writes to its own file in `firefly/<planet>/worker_logs/` and the status line
counts the batches (`Sampling batches: 14 of 40 done · 1:12:03 elapsed · about 2:05 left · 8 processes`; off a terminal, one line at each
tenth). Three warnings that say nothing about your run (a pandas mixed-type notice on the archives, a pandas parser notice from
TransitFit and a dynesty notice about `walks` with a slice sampler) are left out; every other warning is shown. See ADR 0038.

# Mast

The Mikulski Archive for Space Telescopes (MAST) is a NASA-funded project to
support, and provide to the public, a variety of astronomical archives, with a primary
focus on space-based telescopes operating in the optical, ultraviolet, and near-infrared
parts of the spectrum.

The time series photometry (Tenenbaum and Jenkins, 2018) captured by TESS was
mainly at 120 second cadence for its primary mission, with baselines ranging from
approximately 27 days to a year depending on sector overlapping. The entirety of CCD’s
are known as Full-Frame Images (FFI). Groups of pixels are downloaded at shorter cadence
to obtain a faster cadence for a subset of targets, known as Target Pixel (TP) files. Pixels
around the star are stored as arrays in the TP, one image per stamp. Aperture photometry
is then performed on each image which creates an array of fluxes known as Light Curve
(LC) files.

Lightcurves contain flux time series derived from calibrated two minute and twenty
second target pixels. Two photometry types are available, Simple Aperture Photometry
(SAP) and Pre-Search Data Conditioning SAP (PDCSAP). PDCSAP is a flux time
series which has common instrumental systematics removed using the Cotrending Basis
Vectors (CBV). The CBV’s represent a set of systematic trends present in the lightcurve
data for each CCD.
```python
from firefly import mast

mast('wasp43b')
```
```python
Target: WASP-43 b, the closest match to 'wasp43b' (88%); also close: WASP-3 b (80%), WASP-4 b (80%), WASP-13 b (75%).

Searching MAST for WASP-43 b (TIC 36734222).

Query from MAST returned 29 data products for WASP-43 b (TIC 36734222).

+--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------+
| Product                                                                        |   TIC ID |   Cadence | HLSP              | Mission   |
|--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------|
| hlsp_cdips_tess_ffi_gaiatwo0003767805209112436736-s0035-cam1-ccd2_tess_v01_llc | 36734222 |      1800 | CDIPS             | TESS      |
| hlsp_diamante_tess_lightcurve_tic-0000000036734222_tess_v1_llc                 | 36734222 |      1800 | DIAMANTE          | TESS      |
| hlsp_gsfc-eleanor-lite_tess_ffi_s0009-0000000036734222_tess_v1.0_lc            | 36734222 |      1800 | GSFC-ELEANOR-LITE | TESS      |
... 22 more products ...
| tess2025042113628-s0089-0000000036734222-0286-a_fast                           | 36734222 |        20 | SPOC              | TESS      |
| tess2025042113628-s0089-0000000036734222-0286-s                                | 36734222 |       120 | SPOC              | TESS      |
| tess2026033082000-s0100-0000000036734222-0302-a_fast                           | 36734222 |        20 | SPOC              | TESS      |
| tess2026033082000-s0100-0000000036734222-0302-s                                | 36734222 |       120 | SPOC              | TESS      |
+--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------+
```
# Priors

To establish a priority list two conditions must be considered. The minimum
ephemera required for retrieval consist of the period P, transit mid-point t0,
semi-major axis a, inclination i and the ratio of the planet to its host star rp. The
additional values of eccentricity ecc and periastron w are optional, and taken into
account if they exist. Otherwise default values of ecc 0 and w 90 are used.
A viable candidate should satisfy both the existence of a full set of ephemera and a light
curve data product. In lieu of this, each archive was tested to ascertain which provided
the most candidates with full prior information, comprising of the Extrasolar Planets
Encyclopedia (Schneider et al., 2011), the NASA Exoplanet Archive (Akeson et al.,
2013), and the Exoplanet Orbit Database (Wright et al., 2011).

```python
from firefly import priors

priors('wasp190b', 'spearnet')
```
```python
Priors generated from the SPEARNET Archive for WASP-190 b (TIC 116156517).

+-------------+----------------+--------------+-------------+----------+
| Parameter   | Distribution   |      Input A |     Input B |   Filter |
|-------------+----------------+--------------+-------------+----------|
| P           | fixed          |    5.3677337 |             |          |
| t0          | gaussian       | 2457799.1336 |       0.007 |          |
| a           | gaussian       |  0.064317315 | 0.012863463 |          |
| inc         | gaussian       |    86.547126 |   17.309425 |          |
| w           | fixed          |           90 |             |          |
| ecc         | fixed          |            0 |             |          |
| rp          | uniform        |  0.040574652 |  0.12172396 |        0 |
| t14         |                |    307.73573 |             |          |
| host_T      |                |         6400 |         320 |          |
| host_z      |                |        -0.02 |        0.05 |          |
| host_r      |                |          1.6 |        0.08 |          |
| host_logg   |                |         4.17 |      0.2085 |          |
+-------------+----------------+--------------+-------------+----------+
a = 0.064317 AU is a/R* = 8.64 for a host radius of 1.6 solar radii.
```

# JWST

The James Webb Space Telescope (JWST) observes transits as time series with
NIRISS, NIRCam, NIRSpec and MIRI, and its stage 3 products are hosted on MAST
alongside TESS. Firefly can fit the white-light curve of every public JWST time
series observation of a target, either on its own or simultaneously with TESS.
Each instrument mode is passed to TransitFit as its own filter, with a boxcar
bandpass used for the limb-darkening coefficients, so that P, t0, a and inc are
shared across all of the data while rp and the limb-darkening coefficients are
fitted per filter. The telescope is chosen with the mission argument.

```python
from firefly import firefly

firefly('wasp39b', mission='jwst')            # JWST only
firefly('wasp39b', mission=['tess', 'jwst'])  # TESS and JWST in a single fit
firefly('wasp39b', mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
```
Without jwst_instruments every public observation with a known bandpass is used.
The output below is for the last call, which fits TESS together with NIRISS only.
```python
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

Fitting the same target in each mode with the same nlive gives consistent
parameters. For comparison, published values for WASP-39 b include an a/r* of 11.37,
an inclination of 87.75 degrees and an rp/r* of 0.1457 (Maciejewski et al. 2016,
arXiv:1603.03268), an a/r* of 11.5, an inclination of 87.83 degrees and an rp/r* of
0.1446 (Kirk et al. 2019, arXiv:1908.02358), and an a/r* of 11.37 to 11.42 and an
rp/r* of 0.1451 to 0.1460 for the NIRISS white-light curve fitted with six
pipelines (Feinstein et al. 2023, arXiv:2211.10493). The rp/r* depends on
wavelength, so it is only comparable between similar bands. This table shows that
the modes agree with each other and sit within the spread of published values. It
does not validate the fit, and the uncertainties are probably still too small to quote
(see below).

| Mission       | nlive | a/r*  | inc (deg) | rp/r*                        |
|---------------|-------|-------|-----------|------------------------------|
| TESS          | 800   | 11.38 | 87.76     | 0.1429                       |
| JWST (NIRISS) | 800   | 11.45 | 87.79     | 0.1449                       |
| TESS + JWST   | 800   | 11.42 | 87.77     | 0.1434 (TESS), 0.1449 (JWST) |

The same three modes were run for WASP-43 b, using TESS (a 10% sample of its 138
transits) and the MIRI LRS white-light curve of programme 1366, all at nlive=800.

| Mission       | a/r*          | inc (deg)     | rp/r*                            |
|---------------|---------------|---------------|----------------------------------|
| TESS          | 4.772 ± 0.045 | 81.84 ± 0.18  | 0.1581                           |
| JWST (MIRI)   | 4.894 ± 0.035 | 82.29 ± 0.14  | 0.1572                           |
| TESS + JWST   | 4.857 ± 0.027 | 82.14 ± 0.11  | 0.1578 (TESS), 0.1574 (MIRI)     |

For comparison the SPEARNET analysis of WASP-43 b (A-thano et al., arXiv:2604.05907)
finds an a/r* of 4.83 and an inclination of 82.03 degrees from TESS, 4.839 and 82.04
degrees from JWST, and a weighted mean over its four datasets of 4.845 and 82.12
degrees, and Gillon et al. (2012, arXiv:1201.2789) find 4.918 and 82.33 degrees. The joint
fit agrees with the paper's weighted mean, while the single-mission fits sit either side
of the paper's per-dataset values by about the spread between its datasets. The full
comparison, with plots for every mode, is in
[docs/wasp43b-report.md](docs/wasp43b-report.md).

Folded and density plots are written for every filter, for example
`firefly/plots/density/WASP-39 b filter_1.png`, with filter_0 being TESS in a joint
fit. The scatter and cadence differ a lot between missions, so each filter is
plotted and measured on its own and they are never pooled. Example density plots
for WASP-39 b are shown below for each mode.

TESS only, `firefly('wasp39b')`:
<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_tess.webp#center">
</p>

JWST only, `firefly('wasp39b', mission='jwst')`:
<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_jwst.webp#center">
</p>

TESS and JWST together, `firefly('wasp39b', mission=['tess', 'jwst'])`, which
gives one plot per filter. Filter 0 is TESS:
<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_tess_jwst_filter_0_tess.webp#center">
</p>

and filter 1 is JWST:
<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_tess_jwst_filter_1_jwst.webp#center">
</p>

JWST support is experimental. It is suitable for checking geometry, ephemerides and
broadband depths, and not for precision transit depths or transmission spectra. The
literature comparison behind these notes, and suggested improvements, are in
[docs/jwst-fitting-research.md](docs/jwst-fitting-research.md). Please note the
following.
- Fitting TESS and JWST together in a single TransitFit run has no published
precedent that we could find. The TransitFit paper (Hayes et al.) shares the orbital
parameters between JWST and HST data from a single epoch, and the SPEARNET WASP-43 b
paper (A-thano et al., arXiv:2604.05907) fitted each mission in a separate run and
combined the results. Compare a joint fit with `mission='tess'` and `mission='jwst'`
runs of the same target.
- A single ephemeris is assumed across all missions, which can be years apart.
The TransitFit paper warns that this mode is inaccurate if transit timing variations
are present and that it cannot detect them. They are not modelled, and fit_ttv is not
supported.
- The uncertainties are probably still too small. The flux error starts as a single
constant estimated from the point-to-point scatter, because MAST does not provide one.
For fits that include JWST, `error_scaling` (a fitted jitter for every curve, added in
quadrature as a fraction of the flux) and a 10 times inflation of the LDTk
limb-darkening uncertainties (as in the TransitFit paper) are on by default, and can be
changed with `error_scaling` and `ldtk_uncertainty_multiplier`. The fitted jitter for
the NIRISS curve was tiny (of order 1e-5), so the larger errors come mostly from the
limb-darkening inflation. Red noise is still not modelled. The TESS-only path uses
neither option.
- Only a polynomial baseline is fitted. Published JWST analyses usually also trim the
initial ramp and model tilt events or decorrelate against the detector position.
- Only the stage 3 white-light curve is used, not the spectroscopic channels. This
`_whtlt` product sums the spectrum over all wavelengths, and its units and fitness
for science use are not documented.
- The bandpasses used for limb darkening are approximate boxcars (see
`_JWST_BANDPASS` in `firefly/missions/jwst.py`), and published analyses warn that fixed
theoretical coefficients can bias depths. Observations of a mode with no known
bandpass are skipped, as are those still within their proprietary period. MIRI has
not been tested.
- The detrending limits default to [[-1000, 1000]] for TESS, and to [[-1, 1]]
whenever JWST is included, as the curves are normalised to unity first. The wider
limits let the polynomial run away on normalised flux.
- In a joint fit the period prior is narrowed to the archive uncertainty (or fixed
if there is none) and t0 is moved to the epoch nearest the data. The archive period
comes from a single source, which for WASP-39 b is several sigma above more recent
ephemerides, so check it against a recent one.
- Fits with many light curves have many free parameters. The dynesty documentation
suggests about 10 live points per dimension for slice sampling, so 250 to 340 for
the 25 to 34 parameters here, and the TransitFit paper warns that high
dimensionality makes nested sampling unstable. With nlive=50 the TESS and joint fits
landed at the wrong phase. The JWST-only fit has 5 parameters and gave the same
answer at nlive=50 and nlive=400.
- Fitting several JWST modes together: if no filter has 3 curves (for example one visit per
instrument mode), TransitFit's `folded` mode cannot measure the period and folded the
curves out of line (a/R\* 11.02 against 11.41 for NIRISS with G235H). Firefly then fits every
curve together (`fitting_mode='all'`) and says so. A folded run with several filters writes
`fold_alignment.csv` into the run folder and warns about any filter more than 3 sigma off
the ephemeris it was folded with. See `docs/adr/0010-fold-only-when-the-period-can-be-measured.md`.
- The period and t0 priors are centred on an ephemeris measured from the curves themselves
(version 0.17, ADR 0015): a mid-time for each curve and a linear fit across them, used when it
measures the period better than the archive. Firefly prints `Data ephemeris from N of M curves`,
and warns if its period is more than 3 sigma from the archive's. `data_ephemeris=False` keeps
the archive's priors. The same check of a folded run now also slides each filter's folded curve
along the folded model, and warns about a filter more than 3 sigma and 60 s from it (NIRISS, which
is timed to seconds, would otherwise pass for hundreds of seconds). Not yet checked in a real fit
with the new priors.
- Eccentricity (version 0.22, ADR 0020): a transit light curve alone cannot measure it, so a fit
with JWST or your own curves now fixes a circular orbit when the NASA Archive's eccentricity is
under 2.45 times its error, which means it was not detected, and prints a line saying so (the other
archives give no measured error, so nothing changes with them). The
uncertainties then assume a circular orbit. `fit_eccentricity=True` takes the archive's eccentricity
priors as before and `False` always fixes a circular orbit. A TESS-only fit (version 0.34, ADR 0039) now fixes a circular
orbit whatever the archive gives, for the same reason and with the same line saying so, unless `fit_eccentricity=True`.
- Ephemeris (version 0.24, ADR 0025): the period and mid-time priors now start from ExoClock's ephemeris (Kokori et al.,
arXiv:2511.14407) where it has the planet, and from NASA's otherwise. On TESS transits from 2024 on it was closer than NASA's for
85% of 318 planets. NASA's replaces it only when the two disagree and the planet's own timings favour NASA. The run prints which
it used and why; `ephemeris_source='nasa'` is the earlier behaviour. ExoClock states no licence.
- With `nprocs` above 1, start Python with `OPENBLAS_NUM_THREADS=1`,
`MKL_NUM_THREADS=1` and `OMP_NUM_THREADS=1`.
Otherwise the TransitFit worker processes can sit idle indefinitely.
- With `nprocs` above 1, call `firefly()` from a script under
`if __name__ == '__main__':`. On macOS and Windows the worker processes start by
importing the script again, so without the guard each worker runs the whole
pipeline too. The guard is not needed with `nprocs=1`.
- Only WASP-39 b has been checked in detail, with NIRISS for JWST.

# Your own light curves

Reduced light curves from any source (a ground telescope, HST, anything with a time,
a flux and an error) can be fitted as more TransitFit filters, alone or together with
TESS and JWST (version 0.12). Describe each file in a list of dicts, or in a JSON file
holding one, and name `'external'` in `mission`:

```python
from firefly import firefly

curves = [dict(
    path='table4.txt', format='mrt', time_system='BJD_TDB', detrended=True,
    columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
    filters={'g': {'profile': 'SLOAN_g.csv', 'unit': 'angstrom'},
             'r': {'profile': 'SLOAN_r.csv', 'unit': 'angstrom'}})]
firefly('hatp26b', mission='external', external_curves=curves, seed=1, nlive=800)
```

Firefly reads the file, writes one curve per epoch, normalises it, registers each
filter and tells TransitFit not to detrend curves marked `detrended`. Things to know:

- `time_system` is required and only `'BJD_TDB'` is accepted. If a table gives BJD minus a
  constant (2450000, or 2457000 for BTJD), add `time_offset` with that constant. Firefly
  will not guess the system, and rejects times that are not Julian dates.
- A filter is either `[low, high]` in nm, or a profile (a csv with a header line, then
  wavelength and transmission) with its unit, `'nm'`, `'angstrom'` or `'m'`. The unit is
  required because it cannot be told from the numbers.
- A file with an `epoch` column gives one curve per filter and epoch, used as it is. A
  file without one is cut into epochs with the planet's ephemeris, as for TESS.
- `format` is `'csv'` (Time, Flux, Flux err unless `columns` says otherwise) or `'mrt'`, the
  machine-readable table of a journal; the SPEARNET HAT-P-26 b light curves of A-thano et
  al. (AJ 166, 223) are one.
- The limb-darkening uncertainty is inflated by 10 when JWST or HST is in the fit, as the TransitFit paper does for
  HST; other data keep 1 unless you pass `ldtk_uncertainty_multiplier`.
- Data for the SPEARNET planets are published as tables with the journal articles; see
  ADR 0009 (`docs/adr/0009-external-light-curves.md`) for where.

# Hubble WFC3 light curves

HST WFC3/IR spatial-scan curves carry a ramp in every orbit, a slower trend over the visit and a small offset
between forward and reverse scans. `mission='hst'` finds a planet's G141 transit visits on MAST, downloads them,
reduces them with Iraclis (a dependency of Firefly, run in this process) and fits them with the model of the
TransitFit paper (Hayes et al., arXiv:2103.12139, Sec. 3.4, Eq. 29), dropping the first orbit of each visit and the
first exposure of each later orbit as the paper did (version 0.25, ADR 0032; before that the visits had to be
reduced by hand and passed as an external curve with `systematics='wfc3'`, which is no longer accepted).

```python
from firefly import firefly

firefly('wasp43b', mission='hst', hst_visits=['iccz30', 'iccz31', 'iccz32'], nlive=800)
```

```
WASP-43 b: 3 G141 visits: iccz30, iccz31, iccz32
  left out iccz34: no whole transit after the first orbit
  left out iccz35: no whole transit after the first orbit
  left out iccz37: fewer than two orbits
  left out iccz38: fewer than two orbits
  left out iccz39: fewer than two orbits
  left out iccz53: no whole transit after the first orbit
  left out iccza8: no whole transit after the first orbit
  left out icczb7: no whole transit after the first orbit
  left out icczb8: no whole transit after the first orbit
  left out icczb9: no whole transit after the first orbit
iccz30: already reduced
iccz31: already reduced
iccz32: already reduced
HST curves: 3 WFC3 G141 visits, 162 points.
  iccz30: 4 orbits, 54 points (21 dropped: the first orbit and the first
exposure of each other), scatter 3.36e-03
  iccz31: 4 orbits, 54 points (21 dropped: the first orbit and the first
exposure of each other), scatter 3.51e-03
  iccz32: 4 orbits, 54 points (21 dropped: the first orbit and the first
exposure of each other), scatter 3.43e-03
Light curves: 3 in 1 filter.
  HST WFC3 G141 (1100-1650 nm)   3 curves     162 points

Ephemeris priors: P sigma 1.00e-06 d (archive uncertainty); t0 moved 1331 epochs from 2455528.8677 to 2456611.6030 to sit on the data.
No data ephemeris (0 of 3 curves could be timed): 0 distinct epochs could be
timed, at least 3 are needed; the archive values are used.
Passing 3 curves in 1 filter to TransitFit: nlive 800, 8 processes.
```

This is a second run: the three visits were reduced the first time and are found again in the cache
(`firefly/data/hst/<planet>/iraclis-<version>/`, outside the run folder, so a later fit of the same planet skips the
reduction). The first run prints `iccz30: 79 files downloaded` and `iccz30: reducing` for each visit instead. The first
time Iraclis fetches its calibration files (about 530 MB) into your home folder with its own downloader, a visit is
about 200 MB, and the three visits took 27.6 minutes in all (Iraclis 1.5.4).

Things to know:

- **Which visits.** Without `hst_visits` Firefly keeps the dedicated transit visits only: a whole transit after the
  first orbit, no secondary eclipse in the visit, and at most five orbits. Eq. 29 was validated on four-orbit visits;
  WASP-43 b's two eight-orbit phase-curve visits (`iccza7`, `iccza9`) are left out unless you name them, and a named
  visit of more than five orbits is fitted with a warning. The limit of five is a boundary of what was tested and has no
  published support.
- **The band** is Iraclis' white light, 1100 to 1650 nm, one TransitFit filter for all visits; G141 only.
- **Result.** The three visits of WASP-43 b (HST programme 13467) gave a/R\* 4.61 +- 0.06, i 81.3 +- 0.2 and
  Rp/R\* 0.1590 +- 0.0005 in the run above. The TransitFit paper's six visits and a narrower band give 4.951, 82.44 and
  0.15764 (Table 6); Kreidberg et al. 2014 give 4.872, 82.1 and 0.1597. The a/R\* gap is unexplained (ADR 0011).
  The sampler is unseeded: a second run gave 4.62 +- 0.06, 81.3 +- 0.2 and 0.1589 +- 0.0006, and the same three visits through the earlier external route on the same code gave 4.58 +- 0.06, 81.2 +- 0.2 and 0.1590 +- 0.0005, so the route does not change the fit within 0.6 sigma (ADR 0032).
- The fitted detrending coefficients in the results tables are `q`, five per visit in [-1, 1], that map to the model's
  s, v1, v2, a and b (`firefly.missions.hst_systematics.coefficients`).
- HST curves are not used for the data ephemeris (their ramps bias a time), so a fit of HST alone reports "No data
  ephemeris" and uses the archive's; the limb-darkening uncertainty is inflated by 10, as the paper does for HST.
- HST can join other missions in one fit (`mission=['tess', 'jwst', 'hst']`, ADR 0014, Firefly's own extension). **Treat
  such a result with care**: the first real run of all four kinds of data (HAT-P-26 b, example 07) did not converge
  in its shared geometry, and neither the period-drift warning nor the fold-alignment report noticed; version 0.17
  centres the period on the data and 0.18 reports folded batches that disagree. Compare the shared a/R\* and inclination
  with each filter's own fit before using them.
- With three or more visits TransitFit fits in `folded` mode, as the paper did; with fewer the fit is `all` (ADR 0010).
- A narrower band gives noisier geometry: one 21 nm bin of the same visits (the paper's band) gave a/R\* 4.12 +- 0.18,
  i 79.8 +- 0.7 and Rp/R\* 0.1609 +- 0.0013 in an earlier run.

`reduce_hst('wasp43b')` reduces and caches the visits without fitting them and returns the cache folder.

# Kepler, K2 and CHEOPS

`mission='kepler'`, `'k2'` and `'cheops'` fit the public light curves of those telescopes, alone or with any other mission
(version 0.26, ADR 0028). Kepler and K2 come from MAST (PDCSAP flux, quality flag 0; Kepler uses short cadence where a
quarter has it), CHEOPS from the DACE archive (needs `dace-query`; the pipeline's default aperture, the newest version of
each visit, BJD in TT). Long cadence points are modelled as integrated over their exposure, with the number of sub-exposures
chosen so that the model's own integration error stays under half a sigma (Kipping, arXiv:1004.3741). Each telescope is
one TransitFit filter with its own band, taken from the response table shipped with pycheops (GPL-3.0, with no stated
origin): above 5% of its maximum the Kepler band runs from 415 to 890 nm (Koch et al., arXiv:1001.0268, give 423 to 897) and the CHEOPS band
from 365 to 1015 nm (**not compared with a published number**).

```python
from firefly import firefly

firefly('kelt11b', mission='cheops')
firefly('tres2b', mission='kepler', curve_sample=0.1)
```

```
CHEOPS: 14 visits of KELT-11 b, newest version of each, 1.7 arcsec from the archive position.
Cut 14 epochs from 14 files: kept 1, discarded 13 with no data within 0.25 x T14 of a predicted transit (epochs 0; epochs 0; epochs 0; epochs 0; epochs 0; epochs 0; epochs 0; epochs 0; epochs 0; epoch
Light curves: 1 in 1 filter.
  CHEOPS    1 curve    1512 points
```

```
Kepler: 15 quarters of kplr011446443 (0 short cadence).
Cut 452 epochs from 15 files: kept 340, discarded 112 with no data within 0.25 x T14 of a predicted transit (epochs 0; epochs 4-5; epochs 4, 7, 10, 18-19, 21, 32-35; epochs 4, 7, 10-11, 19, 24, 30-32,
Light curves: 340 in 1 filter.
  Kepler  340 curves   12137 points
...
Long cadence curves are integrated over their exposure: filter 0: 27.1 min in 81 sub-exposures (5 TransitFit modules).
```

The first real fits (one run each, nlive 800; ADR 0028 has the table and the scoring):

- **TrES-2 b on Kepler** (34 of 340 curves, 172 minutes): a/R\* 7.758 +- 0.022, i 83.74 +- 0.03, Rp/R\* 0.12754 +- 0.00028,
  each a little further from the NASA consensus than the TESS-only baseline (0.8, 0.35 and 1.2 sigma against 0.1, 0.2 and 0.3), none beyond 1.2 sigma.
- **KELT-11 b on CHEOPS** (one transit visit, 9.6 minutes): Rp/R\* 0.0452 +- 0.0011, 3.4 sigma below the consensus 0.0512, whose error is narrower
  than the spread of the published values (0.0464 to 0.0519). The geometry is not measured by one visit (Firefly's fit has b 0.05, the consensus 0.40, which
  changes the depth by about 0.002); the visit also holds a scattered-light bump in roll angle (20 exposures about 1,600 ppm high) that Firefly does not remove.
- **K2 is experimental**: it uses the Kepler team's PDCSAP product, which the K2 literature says is not enough for K2's pointing systematics, and no K2 fit has been run.
- No roll-angle or other decorrelation terms are fitted for CHEOPS (ADR 0028 explains why none was built); CHEOPS errors are underestimated by the pipeline
  (2.7 times in that visit's out-of-transit data).

# Using Firefly from Python

Firefly is organised as classes, so a new telescope, archive or output is one new
class and not another branch in a long function. You do not need them to run a fit:
the nine public functions below are all that most users call, with the same
arguments as before.

| Call | What it does |
|---|---|
| `firefly(target, ...)` | Fit one planet (see the examples above) |
| `priors(target, archive=...)` | Print or save the priors Firefly would use |
| `mast(target)` | List the TESS products on MAST |
| `tess(...)`, `tess_candidate(...)`, `gen_tess(...)` | Build the lists of TESS targets |
| `oc(...)`, `oc_fold(...)` | O-C plots and periodograms for TTV fits |
| `reduce_hst(target)` | Download, reduce and cache a planet's HST WFC3 visits (`mission='hst'` does this itself) |

The lower level pieces, for building new features on, are:

| Class | Module | Role |
|---|---|---|
| `FitConfig` | `firefly.config` | The settings of one run, with the same defaults as `firefly()` |
| `Mission`, `TessMission`, `JwstMission`, `HstMission`, `KeplerMission`, `K2Mission`, `CheopsMission`, `ExternalMission`, `MISSIONS` | `firefly.missions` | One telescope: finds, downloads and writes its light curves. `MISSIONS` maps the name used in `mission=` to its class |
| `PriorBuilder` | `firefly.prior_builder` | One planet's priors from an archive (`priors()` is a wrapper) |
| `ArchiveCatalog` | `firefly.archive` (shared as `firefly.archive.catalog`) | Downloads and loads the exoplanet archives |
| `TessRetrieval`, `MultiRetrieval` | `firefly.retrieval` | The TESS-only and the multi-mission pipelines |
| `FireflyRun` | `firefly.runner` | Chooses the pipeline and archives the run, also when it fails |

```python
from firefly.config import FitConfig
from firefly.missions import MISSIONS

print(sorted(MISSIONS))
config = FitConfig(mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
config.resolve()      # fills in the defaults that depend on the missions
print(config.missions, config.detrending_limits, config.error_scaling)
```
```
['cheops', 'external', 'hst', 'jwst', 'k2', 'kepler', 'tess']
['tess', 'jwst'] [[-1, 1]] True
```

To fit a random fraction of the curves and pick the same ones again on a later run,
pass a `seed` (version 0.11):

```python
firefly('wasp43b', curve_sample=0.1, seed=43)
```

The seed fixes which curves are chosen. TransitFit's nested sampling has no seed
argument, so two runs with one seed give slightly different fits. TESS-only runs
also write the lower and upper errors of the period, mid-time, a/R\*, Rp/R\* and
inclination to `firefly/data/spear.csv` (columns ending `_lower` and `_upper`, empty
when TransitFit did not write them).

A new mission is a subclass of `Mission` added to `MISSIONS`; see
`firefly/missions/jwst.py` for a full example. Run output still goes to
`./firefly/` in the current directory, and the success message at the end of a TESS
run now prints the folder the zip is really in.

When `nprocs` is above 1, call `firefly()` from under `if __name__ == '__main__':`
(see the notes in the JWST section).

#### Upgrading from 0.9

The version is now 0.10. The old private modules are gone, and a few functions that
nothing used or that did not run were removed. The old code is kept in
`legacy/firefly_legacy.tar.gz`.

| Before | Now |
|---|---|
| `from firefly._archive import priors, tess, tess_candidate, gen_tess` | `from firefly import priors, tess, tess_candidate, gen_tess` |
| `from firefly._utils import mast` | `from firefly import mast` |
| `from firefly._plot import oc, oc_fold` | `from firefly import oc, oc_fold` |
| `from firefly._utils import _fits` (manual MAST download) | `from firefly.missions import TessMission`, then `TessMission(...).download()` (example below) |
| `discover`, `plot_epoch`, `mw`, `lc_plot`, `clip`, `spearnet_archive_ld_params` | Removed. `discover` always raised `NameError` and `plot_epoch` failed under pandas 3 |
| `main.py`, `run.py`, `runray.py`, `firefly.ipynb` in the top folder | Moved to `legacy/` |
| `lightkurve`, `pyastronomy` dependencies | No longer needed |

Why the code is organised this way, and what was changed on the way, is in
`docs/adr/`. Planned work is in `docs/roadmap.md`, and what the pinned TransitFit
offers is in `docs/transitfit-4-review.md`.

# Citing Firefly

```
@misc{firefly,
  author = {Stephen Charles and Joshua Hayes and Eamonn Kerins},
  title = {Firefly - A target selector for use with TransitFit to fit TESS lightcurves.},
  year = {2020},
  publisher = {GitHub},
  journal = {GitHub repository},
  howpublished = {\url{https://github.com/sourestdeeds/firefly}},
}
```
In instances, when the correct target is not found by Firefly, you can download and extract lightcurves from ExoMast by using the following code snippet:

```python
from firefly.missions import TessMission
import os

exoplanet_name = "WASP-91 b"
tic_id="238176110"

exo_folder = f"{exoplanet_name}"
os.makedirs(exo_folder, exist_ok=True)

csv_in_dir, sector_list = TessMission(
    exoplanet_name,
    exo_folder,
    cache=False,
    hlsp=["SPOC"],
    cadence=120,
    bitmask="default",
    tic_id=tic_id,
).download()

print(f"CSV files saved in {csv_in_dir}")
```
These lightcurves can be split into epochs using transitfit.split_lightcurve_file.
