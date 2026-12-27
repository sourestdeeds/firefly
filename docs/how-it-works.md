# How it works

Firefly handles everything which comes before and after a transit is fitted. It generates the priors, downloads and splits the lightcurves, chooses the
settings, and checks the result. The fit itself is performed by [TransitFit](https://github.com/SPEARNET/TransitFit) (Hayes et al., 2021,
arXiv:2103.12139).

## The pipeline

The pipeline consists of the following steps:

```text
planet name ──► archives (NASA, ExoClock, EU, ...) ──► priors ─────────┐
     │                                                                 ▼
     └──► missions (MAST, DACE, your files) ──► split into transits ──► ephemeris from the data
                                                                       │
                       zip + summary ◄── checks and plots ◄── TransitFit (batches, then folded fit)
```

1. Match the name given by the user to the closest name in the NASA Exoplanet Archive, and load the archives.
2. Generate [the priors](guide/priors.md) and print them.
3. Download the lightcurves for each mission, and remove any flagged data.
4. Split the lightcurves into separate transits, keeping up to 0.15 of the period on either side. For fits which use only TESS, if the ephemeris is too
   uncertain to predict the transit, it is searched for first.
5. Measure the time of each transit, and use these to improve the period and t0 where they are more precise than the archive.
6. Check that the transit can be seen in the data.
7. Run TransitFit. By default, the lightcurves are fitted in batches, folded using the resulting period and t0, and then fitted together.
8. Check the result, and give [a verdict](reading-results.md#the-verdict). If a fit which uses only TESS has missed a transit which is present in the
   data, it is repeated once.
9. Save the results and plots, and compare the values with the archive.

## Filters

Each instrument is treated as a separate filter in TransitFit. For TESS this is the measured transmission, whereas for JWST it is approximated by a simple
box. When folding, the period, t0, a and the inclination are shared by all filters, while Rp/R\* and the limb darkening are fitted for each. This is the
same approach as in the TransitFit paper.

Fitting different telescopes in a single run goes further than published work with TransitFit, as explained in
[fitting several missions](guide/joint-fits.md).

## Choices made by Firefly

Many of the settings were chosen as a result of problems found in earlier fits. The most important are listed below.

| Choice | Reason | Record |
|---|---|---|
| The prior on the period is as narrow as its error, and t0 is moved to the transit closest to the data | With a wider prior (σ = P × 10⁻³), WASP-43 b was fitted at the wrong phase, with a period of 0.81426 against 0.81347 | [ADR 0004](adr/0004-centre-tess-ephemeris-priors.md) |
| The ephemeris is taken from ExoClock first, and NASA otherwise | ExoClock was closer to TESS transits from 2024 onwards for 85% of 318 planets. NASA is used where ExoClock is out of date | [ADR 0025](adr/0025-exoclock-ephemeris.md), [0058](adr/0058-when-exoclock-no-longer-knows-the-time.md) |
| Each lightcurve is divided by its median, except for TESS alone | An earlier version of TransitFit, 3.4.1, could not do this with more than one filter | |
| The orbit is circular, unless an eccentricity is clearly detected. For TESS alone, the result is then converted to the eccentric orbit | The eccentricity cannot be measured from transits | [ADR 0020](adr/0020-eccentricity-in-joint-fits.md), [0039](adr/0039-eccentricity-in-tess-only-fits.md), [0066](adr/0066-the-archives-eccentricity-in-a-tess-fit.md) |
| 800 live points are used | With 50, the transit was placed at the wrong phase. Fits with 400 to 800 converged | [The sampler](guide/sampler.md) |
| The period and t0 are combined together when folding | TransitFit averages them separately, which can move a precisely timed transit by several minutes | [ADR 0022](adr/0022-joint-folding-ephemeris.md) |
| No more than 0.15 of the period is kept on either side of a transit | More than this can include the secondary eclipse and phase curve. For WASP-18 b, the limit changed Rp/R\* from 0.0992 to 0.0975, against a published 0.0972. This has only been shown for one planet | [ADR 0037](adr/0037-window-cap-for-short-periods.md) |
| The median of the posterior is reported | The best single sample can fall anywhere within a range of equally good solutions. HD 3167 b was reported with an a/R\* of 2.5 to 4.8 from the same posterior | [ADR 0065](adr/0065-report-the-middle-of-the-posterior.md) |
| Each mission is plotted separately | The scatter and cadence can differ by a factor of 10 | |

Where a choice is not supported by published work, such as the 20% width of the prior on a, or the limit of five orbits for HST, this is stated on the page
which describes it.

## Experimental features

Some options are included in Firefly but disabled by default, until they have been tested on more planets:

- `level_bound` for fits without TESS, which restricts the level of each lightcurve
  ([ADR 0062](adr/0062-level-bound-for-every-mission.md)). If TESS is included, it is the default.
- `error_scaling` for TESS alone, which fits an additional scatter term for each lightcurve ([ADR 0084](adr/0084-a-noise-term-for-tess.md)).
- `a_prior_width='star'`, which calculates the prior on a from the star ([ADR 0051](adr/0051-a-prior-on-a-from-the-star.md)).
- `prior_start='fit'`, which begins from a fast fit ([ADR 0045](adr/0045-a-fast-fit-sets-the-prior.md)).

Two further experiments, on using UltraNest ([ADR 0041](adr/0041-ultranest-as-the-sampler-an-experiment.md)) and on reducing the number of sampled
parameters ([ADR 0042](adr/0042-marginalise-the-nuisance-parameters.md)), are not included in the code. Future plans are described in
[the roadmap](roadmap.md), and the structure of the code in [development](development.md).
