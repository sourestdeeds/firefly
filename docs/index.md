# Firefly

Transit photometry was first suggested as a method of exoplanet discovery by Struve (1952), and expanded upon by
Rosenblatt (1971). HD 209458 b was the first planet seen to transit its star (Charbonneau et al., 2000). It had been found by radial
velocity measurements (Mazeh et al., 2000), which predicted when the transits would occur. The two methods complete each
other: radial velocities alone give only the minimum mass of a planet, because the inclination of the orbit is unknown,
while a transit gives the inclination and the radius. Together they give the mass and the density, which can be compared
with planetary evolution predictions (Guillot, 2005; Baraffe et al., 2008). For this reason, confirmed exoplanets detected
by more than one method provide more complete and accurate constraints on their parameters.

```{image} images/tess_staring_contest.webp
:alt: TESS against the stars
:width: 560px
:align: center
```

Firefly is a pipeline that fits transit lightcurves with [TransitFit](https://github.com/SPEARNET/TransitFit) (Hayes et
al., 2021), a program that uses information about the host and planet parameters, alongside the observation filters, to
couple stellar limb-darkening coefficients across wavelengths and fits the transit parameters simultaneously by nested
sampling. Given the name of a planet, Firefly finds the priors in the exoplanet archives, downloads the lightcurves, splits
them into separate transits and runs the fit. The results and plots are then zipped up and saved to the working directory.

```python
from firefly import firefly

firefly('wasp43b')
```

Firefly began as a pipeline for the Transiting Exoplanet Survey Satellite (TESS) alone. It now also fits the public JWST
white-light curves, HST WFC3 G141 observations (which are reduced by Firefly), Kepler, K2 and CHEOPS data, and
lightcurves supplied by the user, either separately or together in a single fit.

<p align="center"><img src="_static/console_wasp43b.gif" width="824" height="504" loading="lazy" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result"></p>

The aim of Firefly is for a fit of any planet, using only its name and the default settings, to agree with the published
values. How closely this is currently achieved, and where it is not, is described in [checking a fit](checking-a-fit.md)
and [the limitations](limitations.md). A summary of Firefly on a single page is also available as a
[PDF](https://sourestdeeds.github.io/firefly/_static/firefly-infographic.pdf).

## Where to begin

- For a first fit, [install Firefly](install.md), follow [the first example](first-fit.md) and read
  [how the results are presented](reading-results.md).
- For a specific telescope, see [TESS](guide/tess.md), [JWST](guide/jwst.md), [Hubble WFC3](guide/hst.md) or
  [Kepler, K2 and CHEOPS](guide/kepler-k2-cheops.md). It is also possible to fit
  [your own lightcurves](guide/own-curves.md), or [several missions together](guide/joint-fits.md).
- To fit a list of planets, each with its own settings, use a [`Queue`](guide/queue.md).
- To obtain the mass, gravity and eccentricity of a planet from public radial velocities, use
  [`velocities()`](guide/radial-velocities.md).
- If a result appears to be wrong, see [checking a fit](checking-a-fit.md) and
  [troubleshooting](troubleshooting.md). The meaning of each message is given in [the warnings](reference/warnings.md).

## Contents

| Section | Description |
|---|---|
| Getting started | Installation, a first fit, and an overview of the output |
| User guide | A page for each telescope, and for each of the settings available to the user |
| Checking a fit | How to distinguish a good fit from one which only appears to be good |
| Reference | The arguments of `firefly()`, the public functions, the missions, the output files, the warnings and the environment variables |
| How it works | The steps taken from the archive to the final result, and the known limitations |
| Design decisions | A record of each decision (ADR), with the evidence it was based on |
| Project records | The roadmap, the literature index and the research notes |
| Development | How to contribute to Firefly, run the tests and add a telescope |

```{note}
Some features go beyond what TransitFit was designed for, such as fitting several telescopes in a single run, the choice
of priors and the checks made on each fit. These are choices made by Firefly, and are described as such wherever they
appear. Where a choice has no published support, this is also stated.
```

This documentation describes Firefly {{ release }}.

```{toctree}
:hidden:
:caption: Getting started

install
first-fit
reading-results
examples
```

```{toctree}
:hidden:
:caption: User guide

guide/tess
guide/jwst
guide/hst
guide/kepler-k2-cheops
guide/own-curves
guide/joint-fits
guide/timing-variations
guide/radial-velocities
guide/priors
guide/sampler
guide/console
guide/queue
guide/by-hand
guide/target-lists
checking-a-fit
troubleshooting
```

```{toctree}
:hidden:
:caption: Reference

reference/firefly
reference/functions
reference/missions
reference/outputs
reference/warnings
reference/environment
```

```{toctree}
:hidden:
:caption: How it works

how-it-works
limitations
changelog
```

```{toctree}
:hidden:
:caption: Design decisions

design-decisions
```

```{toctree}
:hidden:
:caption: Project records

roadmap
literature
priors-in-the-literature
jwst-fitting-research
hst-support-notes
transitfit-4-review
literature-notes-2026-12-13
literature-review-2026-12-21
literature-review-2027-01-01-neural
review-2026-12-22
radial-velocity-research
atmosphere-research
radio-astronomy-research
wasp43b-report
legacy-differences
review-2026-12-07
```

```{toctree}
:hidden:
:caption: Development

development
citing
```
