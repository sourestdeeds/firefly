# Checking a fit

A fit that finishes is not necessarily a correct fit. `firefly()` catches exceptions and archives them, so **an exit code
of 0 proves nothing**, and several failures are not visible on the console. This page lists what should be read, in the
order in which each failure was found.

## Checks for every fit

1. **Read the verdict** at the end of the run ([what it means](reading-results.md#the-verdict)), and the line `Transit in the data` before the fit. None of 130 good saved fits was called "no valid solution";
   "no inconsistency found" is not a promise that the values are right. No verdict at all means that the run failed: search the output for `Traceback`
   (`python run_fit.py 2>&1 | tee log.txt`, then `grep Traceback log.txt`). A failed run is archived in `firefly/Exception/`.
2. **Open the folded plot** (`firefly/plots/folded/<planet>.png`, or the density plot). The transit should be centred at phase 0,
   the baseline flat at 1 and the residuals without structure. In a multi-mission fit, every filter's panel should be centred.
3. **Read every `Warning:` line** ([the list](reference/warnings.md)).
4. **Compare with the archive in the result block**, remembering that the archive's value is one published solution, not the truth.
   Archive values are often from a single source that can be the outlier among published values (the NASA period and inclination
   for WASP-39 b are).

## Failures that are not visible on the console

These are given in the order in which they were found.

1. **A fit with no transit in it.** Open `curve_levels.csv` in the zip: curves whose fitted, detrended median is more than 5% from 1 mean
   a flat model, and Firefly warns ([ADR 0034](adr/0034-wrong-level-curve-check.md)). Check the impact parameter `b = a/R* × cos i`
   (for a circular orbit) against `1 + Rp/R*`: above it, the planet misses the star and there is nothing to fit. The cause is TransitFit's wide prior on each curve's
   normalisation constant, which for precise photometry makes a flat model score better than a transit with a wrong constant
   ([ADR 0040](adr/0040-bound-the-normalisation-constant.md)). `level_bound=0.05` holds that constant and gave the transit back in every such case tried
   ([ADR 0047](adr/0047-which-half-of-b5-failed.md)); it is off by default until it has been compared on planets that already fit well, and a TESS fit that lost a transit that is in the data is made once more with it.
2. **Errors that are too small.** A TESS-only fit has no jitter term. A chi-squared per point of 2 to 3 on the folded plot means that the
   errors are too small by its square root, 1.4 to 1.7 times, and any significance is overstated by that factor. A jitter term widened 55 Cnc e's
   errors 1.5 times and changed nothing for three planets whose scatter already matched their errors ([ADR 0047](adr/0047-which-half-of-b5-failed.md)).
3. **Sectors at different levels.** TESS sectors of one star can differ by 1 to 3% in median flux. Anything that assumes one level for
   all curves excludes the true level of an outlying sector.
4. **A shallow planet that is reported differently each run** (before 0.52.0). Along the a/R\*, inclination and impact-parameter degeneracy the light curves hardly tell the solutions apart, and TransitFit's value, the sample of highest likelihood, falls anywhere along it by chance: HD 3167 b was reported at a/R\* 2.5 to 4.8
   from one and the same posterior, 4.2 to 4.4 with an error of 0.5 ([ADR 0063](adr/0063-does-another-solution-fit.md)). A run now reports the median ([ADR 0065](adr/0065-report-the-middle-of-the-posterior.md)); in an older zip look at `results_with_asymmetric_errors.csv`: 2.82 -0.11 +1.76 is a value in the tail. **Repeat the run before concluding**, and read the per-curve levels, b against 1 + Rp/R\*, and
   the chi-squared per point. 55 Cnc e's geometry (a/R\* 2.61 and i 73° against 3.52 and 84.65°) is still unexplained after the
   normalisation is fixed.
5. **Fold alignment.** In a multi-filter folded fit, read `fold_alignment.csv`: a filter more than 3 sigma and 60 s from the ephemeris it was
   folded with was folded out of line.
6. **Period drift.** A joint fit of data years apart can put a curve at the wrong phase if the period prior is wide; the run warns when
   the prior lets the furthest curve drift more than a quarter of the transit duration.

## Against the literature

The pass criteria used for WASP-39 b: no traceback, a/R\* about 11.4, inclination about 87.8°, Rp/R\* about 0.145, every folded panel
centred at phase 0, and a fitted jitter that is not pinned at its limits (the jitter, `escale`, is one per curve, in
`output_parameters/filter_N_parameters/filter_N_summary.csv`). Compare the modes (`'tess'`, `'jwst'`, `['tess', 'jwst']`) with each other and
with published values read from the papers, not from memory.

The project's own register of published values is `docs/reference-values.csv`, and
[the WASP-43 b report](wasp43b-report.md) is a worked comparison against a published SPEARNET analysis. The tools that score a run
against published values are in `validation/scoreboard/` (see [development](development.md)).

## Uncertainties

The uncertainties are probably still too small to quote in a JWST or joint fit, red noise is not modelled, and a circular orbit is assumed
where Firefly fixes the eccentricity. An error bar is a statement about this fit, given these priors, and is not a final value.
