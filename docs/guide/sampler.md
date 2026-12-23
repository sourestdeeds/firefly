# The sampler and its settings

TransitFit samples the posterior with nested sampling ([dynesty](https://dynesty.readthedocs.io)). Firefly passes these
settings through; `firefly()` lists them as "sampler settings".

| Argument | Default | Meaning |
|---|---|---|
| `nlive` | `800` | Live points: the number that Firefly's acceptance runs use (2000 before 0.54.0, [ADR 0068](../adr/0068-defaults-that-are-tested.md)). Too few gives wrong fits (see below) |
| `dynesty_sample` | `'rslice'` | The sampling method (random slice) |
| `dynesty_bounding` | `'multi'` | The bounding method |
| `walks`, `slices` | `100`, `10` | Passed to dynesty (`walks` is unused by a slice sampler, and a harmless dynesty notice about it is hidden) |
| `dlogz`, `maxiter`, `maxcall` | `None` | Stopping criteria; `None` leaves TransitFit's |
| `fitting_mode` | `'folded'` | TransitFit's `'folded'`, `'all'`, `'2_stage'` or `'batched'`, or `'auto'` (below) |
| `max_batch_parameters`, `batch_overlap` | `25`, `2` | The most parameters in one retrieval in the `'folded'` and `'batched'` modes, and how many filters or epochs adjacent batches overlap by |
| `limb_darkening_model`, `ld_fit_method` | `'quadratic'`, `'coupled'` | Passed to TransitFit |
| `nprocs` | `None` | Worker processes. `None` takes the cores this process may use less 2, at most 8 (it was 1 before 0.54.0). It is 1 when `detrending_list` holds a model defined in your own script, which would need a guard ([install](../install.md)), and when `firefly()` runs inside a worker process of yours |

## How many live points

Fits with many curves have many free parameters. The dynesty documentation suggests about 10 live points per dimension for slice
sampling, so 250 to 340 for the 25 to 34 parameters of a joint fit, and the TransitFit paper warns that high dimensionality makes
nested sampling unstable. **`nlive=50` with 19 to 34 parameters gave wrong-phase TESS and joint fits, with two identical runs
disagreeing; 400 to 800 converged.** A JWST-only fit has 5 parameters and gave the same answer at 50 and 400. A shallow
planet may need more than one run before the result can be trusted.

The time a fit takes grows roughly in proportion to `nlive`. 800 is a trade between time and accuracy: it is over three times dynesty's advice for the 25 parameters a batch has at most, but it has not been compared with 2000 on the same curves. For a last run that you want to publish, a larger `nlive` costs only time.

**If the machine runs out of memory** give fewer processes: each holds the curves and samples of its batch.

## Fitting modes

- `'folded'` (the default) fits each filter's curves in batches, folds them on the combined ephemeris into a period-folded
  curve per filter, then fits those together (in batches again if needed). P and t0 are **combined together with their
  correlation** from the batch fits (Firefly's fork of TransitFit, [ADR 0022](../adr/0022-joint-folding-ephemeris.md)); a run
  that says "averaged separately" instead used the old method.
- `'all'` fits every parameter simultaneously, with no folding or batching, and should be used with caution above about 30
  parameters (TransitFit's own advice).
- `'batched'` splits the filters into overlapping batches and combines them with weighted means, for many curves with few
  shared filters. `'2_stage'` detrends first and then fits the detrended curves together. `'auto'` lets TransitFit choose.
  Firefly's own tests and validation use `'folded'`.
- With two or more filters and none holding three curves the fold cannot measure the period, and Firefly changes `'folded'` to
  `'all'` itself and says so ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).

## Seeds

`seed` seeds Python's `random`, which chooses the curves (Firefly's `curve_sample` and TransitFit's batch trimming). TransitFit's
nested sampling has no seed argument and is not affected, so two runs with one seed still give slightly different fits.

## Detrending and normalisation

| Argument | Default | Meaning |
|---|---|---|
| `detrending_list` | `[['nth order', 2]]` | A quadratic baseline per curve |
| `detrending_limits` | `None` | Resolved from the missions: ±1000 for TESS alone (with `level_bound`, that as a fraction of the star's flux), ±1 otherwise (with `level_bound`, one for each filter by the length of its curves, never over 1) |
| `normalise`, `detrend` | `True` | Passed to TransitFit |

Each curve also has a normalisation constant with a prior from 0.5 / max to 1.5 / min of its flux in TransitFit. For precise
photometry that wide prior is the cause of the **no-transit fits** (the sampler sits on a flat plateau and returns curves at the wrong
level, and b above 1 + Rp/R\*): [ADR 0040](../adr/0040-bound-the-normalisation-constant.md) shows this, and
`level_bound=0.05` holds the constant within 5% of each curve's level (off by default: [TESS](tess.md#detrending-and-normalisation), [ADR 0055](../adr/0055-bound-each-curves-level.md); [other missions](joint-fits.md#holding-the-levels), for which it has not been tried in a fit, [ADR 0062](../adr/0062-level-bound-for-every-mission.md)). Firefly warns about curves
that came out at the wrong level ([the warning](../reference/warnings.md)).

## What else is being tried

[ADR 0041](../adr/0041-ultranest-as-the-sampler-an-experiment.md) (UltraNest as the sampler) and
[ADR 0042](../adr/0042-marginalise-the-nuisance-parameters.md) (marginalising each curve's level and baseline out of the
sampler) are experiments, **not part of the code**. TransitFit itself can use UltraNest through its `use_ultranest` option.

## Plot settings

`plot`, `marker_color`, `line_color`, `bin_data` and `binned_color` are passed to TransitFit's plots. `plot=False` also
turns off the posterior plots that the folded-batch comparison reads, and a note says so.
