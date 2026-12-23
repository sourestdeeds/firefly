# Checking a fit

A fit which finishes is not necessarily correct. Errors which occur during a fit are saved rather than raised, so a script
can appear to complete successfully without producing a result. More subtle problems, such as errors which are too small,
give no indication at all. This page describes how to check a fit, beginning with the steps which should be taken every time.

## Checks for every fit

1. Read [the verdict](reading-results.md#the-verdict) at the end of the output, along with the line beginning
   `Transit in the data` near the start. If there is no verdict, then the fit has failed. To find the cause, save the output
   with `python run_fit.py 2>&1 | tee log.txt` and search it for `Traceback`. The files from a failed fit are saved in
   `firefly/Exception/`.
2. Look at the folded plot, found at `firefly/plots/folded/<planet>.png`, or the density plot. The transit should be centred
   at phase 0, with a flat baseline at 1 and no pattern in the residuals. If several filters were used, check each of them.
3. Read each line beginning with `Warning:`. Their meanings are listed in [the warnings](reference/warnings.md).
4. Compare the results with the archive values. Each archive value is taken from a single publication, which may itself
   disagree with the others. This is the case for the NASA period and inclination of WASP-39 b.

The verdict is reliable when it reports a failure, as none of the 130 good fits it was tested on were given
`no valid solution`. The opposite is not true, and `no inconsistency found` does not guarantee that the values are correct.

## Problems which are not obvious

The following problems have all been found in real fits.

### A fit without a transit

It is possible for a fit to finish without having found the transit. There are two ways to recognise this:

- The levels of the lightcurves are wrong. In `curve_levels.csv`, any median more than 5% from 1 suggests that a flat line was
  fitted. Firefly gives a warning when this occurs ([ADR 0034](adr/0034-wrong-level-curve-check.md)).
- The planet misses the star. This is the case when the impact parameter, `b = a/R* × cos i` for a circular orbit, is
  greater than `1 + Rp/R*`.

The cause is the wide range of values which TransitFit allows for the level of each lightcurve. For very precise data, a
flat line can score better than a transit at slightly the wrong level, and the sampler becomes stuck
([ADR 0040](adr/0040-bound-the-normalisation-constant.md)).

To prevent this, we can restrict the level with `level_bound=0.05`, which recovered the transit in every case it was tried on
([ADR 0047](adr/0047-which-half-of-b5-failed.md)). It is disabled by default, as it has not yet been compared on enough
planets which already fit well. For fits which use only TESS, it is applied automatically if the transit is missed.

### Errors which are too small

Fits which use only TESS assume that the errors on the data are correct. If they are underestimated, the errors on the
results will be as well. This can be seen in the folded plot as a chi-squared per point above 1. A value of 2 to 3, for
example, means that the errors are too small by a factor of 1.4 to 1.7.

Allowing for additional scatter increased the errors of 55 Cnc e by a factor of 1.5, and made no difference to three planets
whose scatter already matched their errors ([ADR 0047](adr/0047-which-half-of-b5-failed.md)).

### Sectors at different levels

The median flux of a star can differ by 1 to 3% between TESS sectors. Any setting which assumes a single level for all
lightcurves may therefore exclude the correct level of an individual sector.

### Results which change between runs

For a small planet, a range of values for a/R\*, the inclination and the impact parameter can fit the data equally well.
Before version 0.52.0, the reported value was the single best sample, which could fall anywhere within this range. As an
example, HD 3167 b was reported with an a/R\* of anywhere between 2.5 and 4.8, despite the posterior being the same each
time ([ADR 0063](adr/0063-does-another-solution-fit.md)).

The median is now reported instead, which is far more stable
([ADR 0065](adr/0065-report-the-middle-of-the-posterior.md)). For older results, look at the errors in
`results_with_asymmetric_errors.csv`. If one is much larger than the other, such as 2.82 −0.11 +1.76, the value is likely to
be in the tail.

It is still best to repeat the fit of a small planet before drawing any conclusions, and to compare the levels of the
lightcurves, the impact parameter and the chi-squared per point. The geometry of 55 Cnc e, with an a/R\* of 2.61 and an
inclination of 73° against the expected 3.52 and 84.65°, remains unexplained even once the levels are corrected.

### Filters which are not aligned

When several filters are folded together, each should agree with the ephemeris used to fold them. This can be checked in
`fold_alignment.csv`, where a filter which differs by more than 3 sigma and 60 seconds was folded incorrectly.

### Drift in the period

If the data were taken years apart, a small error in the period can place a transit at the wrong phase. Firefly gives a
warning if the prior on the period is wide enough for this to exceed a quarter of the transit duration.

## Comparing with the literature

The best test of a fit is to compare it with published results, using values read directly from the papers. For WASP-39 b, the
following was expected of a good fit:

- No traceback in the output.
- An a/R\* of around 11.4, an inclination of around 87.8° and an Rp/R\* of around 0.145.
- The transit centred at phase 0 for every filter.
- An additional scatter term (`escale`) which is not at its limits. There is one for each lightcurve, found in
  `output_parameters/filter_N_parameters/filter_N_summary.csv`.

It is also useful to compare the results from different missions, for example `'tess'`, `'jwst'` and `['tess', 'jwst']`.

The published values used by Firefly are collected in `docs/reference-values.csv`, and
[the WASP-43 b report](wasp43b-report.md) gives a full comparison with a published SPEARNET analysis. The tools used to
score a fit against published values are in `validation/scoreboard/`, as described in [development](development.md).

## Uncertainties

The errors describe how well the parameters are known given the data, the model and the priors, and should not be treated as
final. For JWST and joint fits in particular, they are probably too small to quote. Correlated noise is not included in the
model, and the orbit is assumed to be circular wherever the eccentricity is fixed at 0.
