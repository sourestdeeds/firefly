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

To fit every TESS lightcurve of a planet, only its name is needed. The name is corrected for basic user input, such that 'wasp43b' is
interpreted as 'WASP-43 b'.

```python
from firefly import firefly

firefly('wasp43b')
```

The data and priors are downloaded automatically, and the results are saved as a zip file in `firefly_runs/`. Other telescopes can be
chosen with `mission`, either alone or together.

```python
firefly('wasp39b', mission='jwst')
firefly('wasp39b', mission=['tess', 'jwst'])
```

A list of planets can be fitted with a `Queue`. Each planet can be given its own settings, which are any of the arguments of `firefly()`.

```python
from firefly import Queue

q = Queue()
q.add('wasp43b')
q.add('hatp26b')
q.add('wasp39b', mission='jwst')
q.run()
```

If a queue is interrupted, running the same script again continues from where it stopped.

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
