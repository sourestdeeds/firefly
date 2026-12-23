# Public functions

Everything most users call is imported from `firefly`. The fitting function, `firefly()`, has [its own page](firefly.md).

| Call | What it does |
|---|---|
| `firefly(target, ...)` | Fit one planet |
| `Queue()` | Fit [several planets](../guide/queue.md), each with its own settings |
| `priors(target, archive=...)` | Print or save the priors Firefly would use |
| `mast(target)` | List the TESS products on MAST |
| `tess(...)`, `tess_candidate(...)`, `gen_tess(...)` | Build and read the lists of TESS targets |
| `oc(...)`, `oc_fold(...)` | O-C plots and periodograms for [timing-variation fits](../guide/timing-variations.md) |
| `period_change(epochs, times, errors)` | Whether mid-transit times show a changing period, with the rate ([timing](../guide/timing-variations.md#is-the-period-changing)) |
| `velocities(target)` | Fit a planet's public [radial velocities](../guide/radial-velocities.md): K, the eccentricity, the gravity and the mass |
| `reduce_hst(target)` | Download, reduce and cache a planet's HST WFC3 visits (`mission='hst'` does this itself) |

## Queue

```{eval-rst}
.. autoclass:: firefly.Queue
   :members: add, run
```

## priors

```{eval-rst}
.. autofunction:: firefly.priors
```

## mast

```{eval-rst}
.. autofunction:: firefly.mast
```

Real output:

```
Target: WASP-43 b, the closest match to 'wasp43b' (88%); also close: WASP-3 b (80%), WASP-4 b (80%), WASP-13 b (75%).

Searching MAST for WASP-43 b (TIC 36734222).

Query from MAST returned 29 data products for WASP-43 b (TIC 36734222).

+--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------+
| Product                                                                        |   TIC ID |   Cadence | HLSP              | Mission   |
|--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------|
| hlsp_cdips_tess_ffi_gaiatwo0003767805209112436736-s0035-cam1-ccd2_tess_v01_llc | 36734222 |      1800 | CDIPS             | TESS      |
...
| tess2026033082000-s0100-0000000036734222-0302-s                                | 36734222 |       120 | SPOC              | TESS      |
+--------------------------------------------------------------------------------+----------+-----------+-------------------+-----------+
```

## reduce_hst

```{eval-rst}
.. autofunction:: firefly.reduce_hst
```

## Target lists

```{eval-rst}
.. autofunction:: firefly.tess

.. autofunction:: firefly.tess_candidate

.. autofunction:: firefly.gen_tess
```

## Is the period changing?

```{eval-rst}
.. autofunction:: firefly.period_change

.. autoclass:: firefly.analysis.period_change.PeriodChange
```

## velocities

```{eval-rst}
.. autofunction:: firefly.velocities
```

## Timing plots

```{eval-rst}
.. autofunction:: firefly.oc

.. autofunction:: firefly.oc_fold
```
