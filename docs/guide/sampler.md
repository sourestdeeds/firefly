# The sampler

TransitFit finds the best parameters using nested sampling, performed by [dynesty](https://dynesty.readthedocs.io). A set of points,
known as live points, is drawn from the priors. The point with the lowest likelihood is then repeatedly replaced by a better one, such
that the points gradually close in on the solution. The default settings are suitable for most planets, and this page describes when it
may be useful to change them.

## Settings

| Argument | Default | Meaning |
|---|---|---|
| `sampler` | `'nested'` | Nested sampling, or `'chains'` for [Markov chains](#markov-chains) |
| `nlive` | `800` | The number of live points |
| `dynesty_sample` | `'rslice'` | The method used to draw new points. The default is random slice sampling |
| `dynesty_bounding` | `'multi'` | The method used to bound the live points |
| `walks`, `slices` | `100`, `10` | Passed to dynesty. `walks` has no effect with slice sampling |
| `dlogz`, `maxiter`, `maxcall` | `None` | When to stop sampling. `None` uses the values from TransitFit |
| `fitting_mode` | `'folded'` | How the lightcurves are combined, as described in [fitting modes](#fitting-modes) |
| `max_batch_parameters`, `batch_overlap` | `25`, `2` | The maximum number of parameters in each batch, and the number of filters or epochs shared between neighbouring batches |
| `limb_darkening_model`, `ld_fit_method` | `'quadratic'`, `'coupled'` | Passed to TransitFit |
| `nprocs` | `None` | The number of processes. `None` uses two fewer cores than are available, up to 8 |

If `detrending_list` contains a function defined in the script itself, or `firefly()` is called from within another process, `nprocs` is
set to 1 unless a value is given.

## Markov chains

Nested sampling begins with the whole of the priors, and much of a fit is spent on narrowing them down. By setting `sampler='chains'`, the
best solution is instead found with an optimiser, and four Markov chains (random walks which visit each solution as often as it is likely)
then explore from there. This takes less time.

```python
firefly('wasp43b', sampler='chains')
```

The chains start from different places, and stop once they agree with each other and hold enough independent samples. If they do not agree,
or no transit is found, the batch is fitted with nested sampling instead. The settings of nested sampling in the table above are otherwise
not used.

There are two differences to be aware of. The evidence is not calculated, although Firefly does not make use of it. In addition, a second
solution which is far from the first may not be found, for which nested sampling is the better choice. For this reason, the default remains
nested sampling ([ADR 0097](../adr/0097-markov-chains.md)).

## Number of live points

More live points explore the posterior more thoroughly, but take longer. The time taken by a fit is roughly proportional to `nlive`.

The documentation of dynesty suggests around 10 live points for each parameter when using slice sampling. For a joint fit, with 25 to 34
parameters, this amounts to 250 to 340. Using too few can give the wrong result, which we have seen in practice:

- With 50 live points and 19 to 34 parameters, the TESS and joint fits placed the transit at the wrong phase, and two identical fits
  gave different results.
- With 400 to 800 live points, the same fits converged.
- With only 5 parameters, a JWST fit gave the same result with 50 as with 400.

The default of 800 is a compromise between time and accuracy, and is over three times the suggested number for the largest batch. It has
not been compared with 2000, the default before version 0.54.0, on the same data
([ADR 0068](../adr/0068-defaults-that-are-tested.md)). For a final result it may be worth using more, as this only costs time. For small
planets, it is also best to repeat the fit.

If the machine runs out of memory, reduce `nprocs`, as each process holds the lightcurves and samples of its own batch.

## Fitting modes

- `'folded'` is the default. The lightcurves of each filter are fitted in batches to obtain the period and t0, folded into a single
  lightcurve for each filter, and then fitted together.
- `'all'` fits every parameter at once. TransitFit advises caution with more than around 30 parameters.
- `'batched'` divides the filters into overlapping batches, and combines the results using a weighted mean. This is intended for a large
  number of lightcurves with few filters in common.
- `'2_stage'` removes the trends first, then fits the corrected lightcurves together.
- `'auto'` allows TransitFit to choose.

Firefly has only been tested using `'folded'`, and `'all'` where folding is not possible. The latter is chosen automatically if there is
more than one filter, and none has at least three lightcurves
([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).

When folding, the period and t0 from each batch are combined along with their correlation, which is a correction made in the version of
TransitFit used by Firefly. If the output reads `averaged separately`, the original method was used instead
([ADR 0022](../adr/0022-joint-folding-ephemeris.md)).

## Random seeds

Setting `seed` ensures that the same lightcurves are chosen each time when using `curve_sample`. The sampler itself does not accept a seed,
so two fits with the same seed will still differ slightly.

## Detrending and normalisation

| Argument | Default | Meaning |
|---|---|---|
| `detrending_list` | `[['nth order', 2]]` | The baseline fitted to each lightcurve. The default is a quadratic |
| `detrending_limits` | `None` | The limits on the coefficients. `None` calculates these from the lightcurves if `level_bound` is used, which is the default for fits which include TESS. Otherwise it uses ±1, or ±1000 for TESS alone |
| `normalise`, `detrend` | `True` | Passed to TransitFit |

TransitFit also fits the level of each lightcurve, and allows this to vary widely, from 0.5 divided by the maximum flux to 1.5 divided by
the minimum. For very precise data this can prevent the transit from being found. A flat line then scores better than a transit at slightly
the wrong level, and the sampler becomes stuck. The result has lightcurves at the wrong level, and an impact parameter above 1 + Rp/R\*
([ADR 0040](../adr/0040-bound-the-normalisation-constant.md)).

To prevent this, `level_bound=0.05` keeps the level of each lightcurve within 5% of its median. It is the default for all fits which
include TESS, and must be set by the user for all others. It is described further for [TESS](tess.md#detrending-and-normalisation) and for [several missions](joint-fits.md#holding-the-levels). Firefly
gives [a warning](../reference/warnings.md) if any lightcurve is found to be at the wrong level.

## Plot settings

The arguments `plot`, `marker_color`, `line_color`, `bin_data` and `binned_color` are passed to TransitFit, and change the appearance of its
plots. If `plot=False`, the results of the batches cannot be compared with each other, and this is stated in the output.

## Experiments

Two alternatives have been investigated, but are not included in Firefly. These are using UltraNest as the sampler
([ADR 0041](../adr/0041-ultranest-as-the-sampler-an-experiment.md)), and removing the level and baseline of each lightcurve from the
sampled parameters ([ADR 0042](../adr/0042-marginalise-the-nuisance-parameters.md)). TransitFit itself provides UltraNest through its
`use_ultranest` option.
