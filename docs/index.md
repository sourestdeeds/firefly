# Firefly

Firefly fits exoplanet transit light curves with [TransitFit](https://github.com/SPEARNET/TransitFit). Name a
planet and it finds the priors in the exoplanet archives, downloads the light curves, cuts them into single
transits, runs the fit and leaves the results, the plots and a zip of the run behind.

```python
from firefly import firefly

firefly('wasp43b')
```

It started as a TESS-only pipeline. It now also fits the public JWST white-light curves, HST WFC3 G141 white-light
curves (reduced for you), Kepler, K2 and CHEOPS, and your own curves, alone or together in one fit.

```{image} images/console_wasp43b.gif
:alt: A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result
:align: center
```

**The aim** is that `firefly('<planet>')`, with nothing hand-edited, lands close to the published values for that planet.
[Checking a fit](checking-a-fit.md) and [what is known to be limited](limitations.md) say how close it gets today
and where it does not.

**New here?** [Install Firefly](install.md), [run a first fit](first-fit.md) and learn
[what the results mean](reading-results.md).

**Fitting another telescope?** [TESS](guide/tess.md), [JWST](guide/jwst.md), [Hubble WFC3](guide/hst.md),
[Kepler, K2 and CHEOPS](guide/kepler-k2-cheops.md), [your own curves](guide/own-curves.md) or
[several missions at once](guide/joint-fits.md).

**Something looks wrong?** [Check the fit](checking-a-fit.md), read the [troubleshooting list](troubleshooting.md) and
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
guide/priors
guide/sampler
guide/console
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
