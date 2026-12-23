# How it works

Firefly is the part of a transit fit that comes before and after TransitFit: it chooses the priors, fetches and cuts the light
curves, decides how TransitFit should run and checks what came out. The fitting itself is
[TransitFit](https://github.com/SPEARNET/TransitFit) (Hayes et al., arXiv:2103.12139).

## The pipeline

```text
planet name ──► archives (NASA, ExoClock, EU, ...) ──► priors ─────────┐
     │                                                                 ▼
     └──► missions (MAST, DACE, your files) ──► split into transits ──► ephemeris from the data
                                                                       │
                       zip + summary ◄── checks and plots ◄── TransitFit (batches, then folded fit)
```

1. **Match the name** to the closest NASA Exoplanet Archive name and load the archives (cached for 7 days).
2. **Build the priors** ([priors](guide/priors.md)) and print them.
3. **Fetch the light curves**: each mission downloads its data and writes it as csv files. Quality masks drop flagged cadences.
4. **Split** each curve into one file per transit (after looking for the transit, if the ephemeris is too uncertain to say when it is; TESS alone, ADR 0060), with the window capped at 0.15 of the period each side (ADR 0037).
5. **Centre the ephemeris**: a mid-time is fitted for every curve with a fixed shape, and a robust weighted line through them gives a
   period and t0 that replace the archive's when they are better (ADR 0004, 0015).
6. **Look for the transit** at the predicted times and say how clearly it stands out (ADR 0054), then **fit** with TransitFit. In `'folded'` mode, first each filter's curves are fitted in batches (parallel across `nprocs`), then every
   curve is folded on the ephemeris that those fits give and fitted together. The period and t0 are combined with their correlation
   (ADR 0022).
7. **Check**: wrong-level curves, fold alignment, batch consistency, period drift, the fitted inclination against its prior, and a verdict on the
   whole: no valid solution, questionable solution or no inconsistency found (ADR 0049). A TESS fit that lost a transit which is in the data is made once more (ADR 0057).
8. **Write** the results, the plots and the zip, and print the fit beside the archive's values.

## Each telescope mode is one filter

An instrument mode is one TransitFit filter (a boxcar bandpass in nm for JWST, the transmission file for TESS). In a folded fit P, t0,
a and the inclination are shared by all filters, while Rp/R\* and the limb-darkening coefficients are per filter. This is the TransitFit
paper's own arrangement. **Joint fits of different telescopes in one run are Firefly's own extension**, described on the
[joint-fit page](guide/joint-fits.md).

## Choices that matter, and why

| Choice | Reason | Record |
|---|---|---|
| Period prior narrowed to the archive uncertainty, t0 moved to the epoch nearest the data | The TESS-style prior (σ = P × 10⁻³, t0 at the archive epoch) let WASP-43 b land at the wrong phase on TransitFit 4.3.0 (P 0.81426 against 0.81347) | [ADR 0004](adr/0004-centre-tess-ephemeris-priors.md) |
| ExoClock's ephemeris first, NASA's where the planet's own timings favour it | Closer to TESS transits from 2024 on than NASA's for 85% of 318 planets. NASA's outright where ExoClock's is out of date and NASA's is not | [ADR 0025](adr/0025-exoclock-ephemeris.md), [0058](adr/0058-when-exoclock-no-longer-knows-the-time.md) |
| Median-normalise curves in Firefly | TransitFit's `median_normalisation` crashed on `None.flux` in 3.4.1 with more than one filter; 4.3.0 skips the empty slots but Firefly's own step is kept | |
| Circular orbit unless detected | A transit cannot measure the eccentricity | [ADR 0020](adr/0020-eccentricity-in-joint-fits.md), [0039](adr/0039-eccentricity-in-tess-only-fits.md) |
| `nlive` of 400 to 800 for TESS and joint fits | 50 gave wrong-phase fits | [Sampler](guide/sampler.md) |
| Fold P and t0 together | TransitFit averaged the filters' P and t0 separately, which can put a precisely timed single visit minutes off | [ADR 0022](adr/0022-joint-folding-ephemeris.md) |
| A window cap of 0.15 of the period | A whole-orbit window holds the secondary eclipse and phase curve (WASP-18 b's Rp/R\* 0.0992 became 0.0975, published 0.0972); **the benefit is shown for one planet** | [ADR 0037](adr/0037-window-cap-for-short-periods.md) |
| Report the median of the posterior, not TransitFit's highest-likelihood sample | That sample leaves the prior out and falls anywhere along a flat posterior: HD 3167 b was reported at a/R\* 2.5 to 4.8 by runs with the same posterior | [ADR 0065](adr/0065-report-the-middle-of-the-posterior.md) |
| Never pool missions in a plot | Scatter and cadence differ by about 10 times | |

Where a choice has no published support (the 20% width of the a/R\* prior; the five-orbit limit for HST visits) the page that
introduces it says so.

## What is in the code and what is not

The design records say which of these are built. At the time of writing **ADR 0041** (UltraNest) and **0042** (marginalising the nuisance
parameters) are experiments, not code. Options that are built and **off by default** until they have been tested on more planets are `level_bound`
(ADR 0055, which came out of ADR 0040, and 0062 for missions other than TESS), `a_prior_width='star'` (ADR 0051) and `prior_start='fit'` (ADR 0045). The [roadmap](roadmap.md) says what is next.

## The code

`firefly()` builds a `FitConfig` (every argument except the target) and a `FireflyRun`, which picks the pipeline and zips the output however
the run ends. The map of the modules is in the [development notes](development.md).
