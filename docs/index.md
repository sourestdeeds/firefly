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

Firefly is a pipeline that fits transit light curves with [TransitFit](https://github.com/SPEARNET/TransitFit) (Hayes et
al., 2021), a program that uses information about the host and planet parameters, alongside the observation filters, to
couple stellar limb-darkening coefficients across wavelengths and fits the transit parameters simultaneously by nested
sampling. Given the name of a planet, Firefly finds the priors in the exoplanet archives, downloads the light curves, cuts
them into single transits and runs the fit. The results, the plots and a zip of the run are left in the working directory.

```python
from firefly import firefly

firefly('wasp43b')
```

Firefly began as a pipeline for the Transiting Exoplanet Survey Satellite (TESS) alone. It now also fits the public JWST
white-light curves, the HST WFC3 G141 white-light curves (which it reduces itself), and Kepler, K2 and CHEOPS data, as
well as light curves supplied by the user, either singly or together in one fit.

<p align="center"><img src="_static/console_wasp43b.gif" width="824" height="504" loading="lazy" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result"></p>

The aim is that `firefly('<planet>')`, with nothing edited by hand, agrees with the published values for that planet.
[Checking a fit](checking-a-fit.md) and [the limitations](limitations.md) describe how closely it does so at present, and
where it does not.

**For a first fit**, [install Firefly](install.md), [run a first fit](first-fit.md) and read
[what the results mean](reading-results.md).

**For another telescope**, see [TESS](guide/tess.md), [JWST](guide/jwst.md), [Hubble WFC3](guide/hst.md),
[Kepler, K2 and CHEOPS](guide/kepler-k2-cheops.md), [your own curves](guide/own-curves.md) or
[several missions at once](guide/joint-fits.md).

**For several planets in a row**, each with its own settings, see [`Queue`](guide/queue.md).

**For the planet's mass, gravity and eccentricity** from the star's public radial velocities, see [`velocities()`](guide/radial-velocities.md).

**If a result looks wrong**, [check the fit](checking-a-fit.md), consult the [troubleshooting list](troubleshooting.md) and
look the message up in [the warnings](reference/warnings.md).

## What the documentation holds

| Section | What it is for |
|---|---|
| Getting started | Install, a first fit, and a tour of what a run leaves behind |
| User guide | One page per telescope and per decision a user can influence (priors, the sampler, timing variations, the console) |
| Checking a fit | How to tell a good fit from one that only looks fine, with the traps found so far |
| Reference | Every `firefly()` argument, the public functions, the missions, the output files, the warnings and the environment variables |
| How it works | The pipeline from archive to result, and what is known to be limited |
| Design decisions | The architecture decision records (ADRs): one per feature, with the evidence and the acceptance test written before the runs |
| Project records | The roadmap, the literature index and the research notes |
| Development | How to work on Firefly, run its tests and add a telescope |

```{note}
Firefly's own extensions to TransitFit (fitting several telescopes in one run, the folded-fit ephemeris fix, the
priors and the checks) are Firefly's choices and are labelled as such wherever they appear. Where a choice has no
published support the page says so.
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
review-2026-12-22
radial-velocity-research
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
