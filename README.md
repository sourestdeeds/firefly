<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/_static/stars.svg">
    <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/_static/stars-night.svg" width="420" alt="Stars that flash as the firefly of the terminal does">
  </picture>
</p>

<h1 align="center"><img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/_static/star.svg" width="44" align="absmiddle" alt=""> Firefly</h1>

<h3 align="center">A target selector for use with TransitFit to fit transit lightcurves from TESS, JWST, HST, Kepler, K2 and CHEOPS.</h3>

<p align="center">
  <a href="https://sourestdeeds.github.io/firefly/"><img alt="Documentation" src="https://img.shields.io/badge/docs-online-b6f23c?style=flat-square&labelColor=0b1220" align="absmiddle"></a>
  <a href="LICENSE"><img alt="Licence: GPL-3.0" src="https://img.shields.io/github/license/sourestdeeds/firefly?color=b6f23c&labelColor=0b1220&style=flat-square" align="absmiddle"></a>
  <a href="https://sourestdeeds.github.io/firefly/install.html"><img alt="Python 3.10 or newer" src="https://img.shields.io/badge/python-3.10%2B-b6f23c?style=flat-square&labelColor=0b1220" align="absmiddle"></a>
  <a href="https://github.com/sourestdeeds/firefly/actions/workflows/docs.yml"><img alt="Documentation build" src="https://img.shields.io/github/actions/workflow/status/sourestdeeds/firefly/docs.yml?branch=main&label=docs%20build&labelColor=0b1220&style=flat-square" align="absmiddle"></a>
</p>

The focus of this investigation is Transit Photometry, which was first suggested as a
method of exoplanet discovery by Struve (1952), and expanded upon by Rosenblatt
(1971). HD 209458 b was the first planet seen to transit its star (Charbonneau
et al., 2000), after it was found via Radial Velocity measurements (Mazeh
et al., 2000). Radial velocities alone give only the minimum mass of a planet, because
the inclination of its orbit is unknown; a transit gives the inclination and the radius.
Together they give the mass and the density, which can then be compared with planetary
evolution predictions (Guillot, 2005; Baraffe et al., 2008). For this reason, confirmed
exoplanets detected via multiple detection methods provide more complete and accurate
constraints on the parameters.

The Transiting Exoplanet Survey Satellite (Ricker et al., 2014) (TESS) is an all-sky
transit survey, whose primary goal is to detect planets smaller than Neptune orbiting bright stars,
allowing follow-up observations to determine planet masses and atmospheric
compositions. TESS has an 85% sky coverage, of which each sector is continuously
observed for 4 weeks. For higher ecliptic latitudes, the sectors overlap creating
photometric time series for durations up to a year. The upper and lower ecliptic poles
are called the continuous viewing zones (CVZ), and are constantly
observed in a yearly rotation between the two poles regardless of sector. Such
multi-sector photometry allows for a steady stream of transits to be observed, which
lends itself well to probe for transit timing variations (TTV’s). Increasing the accuracy
of known parameters through the use of lightcurve fitting programs also benefits from a
consistent single source of observations, as the systematic variance between sectors is
minimal. Over an hour its photometric precision
was expected to be limited to about 60 ppm for bright stars, and to be worse for fainter
ones (Ricker et al., 2014, Figure 8).

<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/tess_staring_contest.webp" width="560" alt="TESS against the stars">
</p>

In this work, I make use of a novel transit fitting program, TransitFit (Hayes et al.,
2021a), which is capable of using information about the host and planet parameters,
alongside the observation filters to couple stellar limb-darkening coefficients across
wavelengths. It was primarily designed for use with transmission spectroscopy studies,
and employs transit observations at various wavelengths from different telescopes to
simultaneously fit transit parameters using nested sampling retrieval.

<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/console_wasp43b.gif" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result">
</p>

<p align="center">
  <img src="https://raw.githubusercontent.com/sourestdeeds/firefly/main/docs/images/density_star_planet_wasp43b.webp#center">
</p>

#### Installation
Firefly requires Python 3.10 or newer.
```bash
pip install firefly-transitfit
```
To install the latest version of the code directly from the repository instead, which requires `git`, use:
```bash
pip install git+https://github.com/sourestdeeds/firefly.git
```
As the TransitFit release on PyPI is no longer maintained, Firefly includes a fork of the
[SPEARNET repository](https://github.com/SPEARNET/TransitFit), with a correction to how the period and t0
are combined in folded fits. The `firefly-tess` package on PyPI is the legacy version, and should be removed first if it is
installed.

#### Dependencies
All dependencies are listed in `pyproject.toml`, and are installed automatically.

#### Usage

- Targets passed are corrected for basic user input. 'wasp43b' is
interpreted as 'WASP-43 b'.
- Initial checks for targets from the exoplanet archive are then taken to ascertain 
whether the prior data extracted has entries in all columns. If there are missing
entries for a given target, the user will be asked whether to proceed.
- All available split curves are fitted with TransitFit, and the results
are then zipped up and time stamped.
- A list of targets can be fitted with a [`Queue`](https://sourestdeeds.github.io/firefly/guide/queue.html).

Background tasks for feeding data to TransitFit include:
- Set the filter path to the TESS Filter.
- Download the EU/NASA/ORG/OEC/ExoClock exoplanet archive data when the cached copy is over 7 days old (checks the file age).
- Download MAST lightcurve data for target TESS Sectors.
- Split the lightcurves into separate transits or epochs.
- Create the data paths to each separate epoch.
- Run TransitFit.
- Zip up and timestamp the output, then delete the working folder.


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
Quality mask 'default': removed 1 of the 80038 cadences with a flux in 5 files. The other 14472 of 94510 (15.3%) were already left empty by the pipeline of the mission (from 7.5% in sector 89 to 24.1% in sector 35).

Splitting up the lightcurves into separate epochs:
Window: 2.9 h (0.15 of the orbit) is kept on either side of each transit, rather than 7.0 h, so that the secondary eclipse and phase curve are not included.
Cut 145 epochs from 5 files: kept 138, discarded 7 with no data within 0.25 x T14 of a predicted transit (sector 9: epochs 13, 29; sector 35: epochs 19; sector 62: epochs 30; sector 89: epochs 33; sector 100: epochs 7, 30).
Light curves: 138 generated, all used.
Levels: each lightcurve is divided by its median and kept within 5% of 1, with detrending limits of +-0.168 of the flux per day.

NASA predicts the transit 6.0 min from ExoClock at the time of the data (0.1 sigma, after increasing the errors). ExoClock is used.
Ephemeris priors: P sigma 1.00e-07 d (the ExoClock error increased by a factor of 2.05); t0 moved by 2875 epochs, from 2457650.4091 to 2459989.1470, to the transit closest to the data.
Ephemeris from the data (138 of 138 curves): P = 0.81347405 +- 1.8e-08 d (archive 0.81347406), T0 = 2459963.92925 +- 2.0e-05.
Priors on P and t0 centred on the ephemeris from the data, with widths of 1.0e-07 d and 1.0e-04 d (5 times its errors, or a minimum value).
Transit in the data: TESS, depth 0.99 +- 0.0015 of the expected, S/N 652 from 138 curves, lasting 1.25 h.
```

# Documentation

The documentation is at **<https://sourestdeeds.github.io/firefly/>**. It includes a guide for each telescope and
for the settings available to the user, a reference for every argument, output file, warning and environment variable, and
a record of the decisions behind each feature. A summary on a single page is available as a
[PDF](https://sourestdeeds.github.io/firefly/_static/firefly-infographic.pdf).

| | |
|---|---|
| Getting started | [Install](https://sourestdeeds.github.io/firefly/install.html), [a first fit](https://sourestdeeds.github.io/firefly/first-fit.html), [reading the results](https://sourestdeeds.github.io/firefly/reading-results.html), [the examples](https://sourestdeeds.github.io/firefly/examples.html) |
| Each telescope | [TESS](https://sourestdeeds.github.io/firefly/guide/tess.html), [JWST](https://sourestdeeds.github.io/firefly/guide/jwst.html), [Hubble WFC3](https://sourestdeeds.github.io/firefly/guide/hst.html), [Kepler, K2 and CHEOPS](https://sourestdeeds.github.io/firefly/guide/kepler-k2-cheops.html), [your own light curves](https://sourestdeeds.github.io/firefly/guide/own-curves.html), [several missions at once](https://sourestdeeds.github.io/firefly/guide/joint-fits.html) |
| Settings | [Priors](https://sourestdeeds.github.io/firefly/guide/priors.html), [the sampler](https://sourestdeeds.github.io/firefly/guide/sampler.html), [timing variations](https://sourestdeeds.github.io/firefly/guide/timing-variations.html), [the console](https://sourestdeeds.github.io/firefly/guide/console.html) |
| Several planets | [`Queue`](https://sourestdeeds.github.io/firefly/guide/queue.html): fit a list of planets, each with its own settings |
| Radial velocities | [`velocities()`](https://sourestdeeds.github.io/firefly/guide/radial-velocities.html): a planet's mass, gravity and eccentricity from public velocities |
| Checking a fit | [Checking a fit](https://sourestdeeds.github.io/firefly/checking-a-fit.html), [troubleshooting](https://sourestdeeds.github.io/firefly/troubleshooting.html), [limitations](https://sourestdeeds.github.io/firefly/limitations.html) |
| Reference | [`firefly()`](https://sourestdeeds.github.io/firefly/reference/firefly.html), [the functions](https://sourestdeeds.github.io/firefly/reference/functions.html), [output files](https://sourestdeeds.github.io/firefly/reference/outputs.html), [warnings](https://sourestdeeds.github.io/firefly/reference/warnings.html), [environment variables](https://sourestdeeds.github.io/firefly/reference/environment.html) |
| Design | [How it works](https://sourestdeeds.github.io/firefly/how-it-works.html), [the design decisions](https://sourestdeeds.github.io/firefly/design-decisions.html), [the roadmap](https://sourestdeeds.github.io/firefly/roadmap.html), [development](https://sourestdeeds.github.io/firefly/development.html) |
| Citing | [Citing Firefly](https://sourestdeeds.github.io/firefly/citing.html) |

The changes in each version are listed in the [changelog](CHANGELOG.md). To report a problem or propose a change, see the
[contributing guide](CONTRIBUTING.md). The source of the documentation can be found in `docs/`, and the working rules of the project in
`CLAUDE.md`.
