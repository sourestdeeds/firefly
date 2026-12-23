# Functions

All of the functions intended for the user can be imported directly from `firefly`. The main function, `firefly()`, is described on [its own page](firefly.md).

| Function | Description |
|---|---|
| `firefly(target, ...)` | Fit a planet |
| `Queue()` | Fit [a list of planets](../guide/queue.md), each with its own settings |
| `priors(target, archive=...)` | Generate [the priors](../guide/priors.md) for a planet without fitting it |
| `mast(target)` | List the TESS data available on MAST |
| `tess(...)`, `tess_candidate(...)`, `gen_tess(...)` | Read or create [the lists of TESS planets](../guide/target-lists.md) |
| `oc(...)`, `oc_fold(...)` | Create the O-C plots for [timing variations](../guide/timing-variations.md) |
| `period_change(epochs, times, errors)` | Test whether [the period is changing](../guide/timing-variations.md#is-the-period-changing) |
| `velocities(target)` | Find the mass, gravity and eccentricity of a planet from [radial velocities](../guide/radial-velocities.md) |
| `reduce_hst(target)` | Download and reduce [HST data](../guide/hst.md) without fitting it |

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

The output for WASP-43 b, with most of the table removed, is as follows:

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
