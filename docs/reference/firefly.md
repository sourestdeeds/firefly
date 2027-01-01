# The `firefly()` function

This page lists every argument of `firefly()`. The only one required is the name of the planet, and the default values are shown in the signature.

```{eval-rst}
.. autofunction:: firefly.firefly
```

## Defaults which depend on the mission

The most suitable value for some arguments depends on the missions being fitted. These are shown as `None` in the signature, and are chosen when the fit begins.

| Argument | TESS alone | All other fits |
|---|---|---|
| `level_bound` | 0.05 | 0.05 if TESS is included. Otherwise it is not used, unless set by the user |
| `detrending_limits` | Calculated from the flux of the star. With `level_bound=False` these are `[[-1000, 1000]]`, as the flux is in electrons per second | A value for each filter if `level_bound` is used. Otherwise `[[-1, 1]]`, as the lightcurves are divided by their median |
| `error_scaling` | `False` | `True`, which fits an additional scatter term for each lightcurve within `[1e-7, 1e-2]` |
| `ldtk_uncertainty_multiplier` | 10 | 10 if JWST or HST is included, and 1 otherwise |
| `fit_eccentricity` | A circular orbit is fitted, unless set to `True`. If the planet is known to be eccentric, the result is [converted](../guide/tess.md#eccentricity) | The orbit is circular, unless the NASA eccentricity is more than 2.45 times its error ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)) |

To see the values which would be used for a particular fit:

```python
from firefly.config import FitConfig

config = FitConfig(mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
config.resolve()      # fills in the defaults that depend on the missions
print(config.missions, config.detrending_limits, config.error_scaling)
```

```
['tess', 'jwst'] [[-1, 1]] True
```

## Errors

Mistakes in the arguments are reported before anything is downloaded:

- `SystemExit` is raised if `curve_sample` is out of range, if a mission is not recognised, or if only one of `'external'` and `external_curves` is given.
- `ValueError` is raised if an entry in `external_curves` is not valid, and names the entry.

Any error which occurs during the fit is not raised. The traceback is printed, and the output is saved to `firefly_runs/Exception/`. It is therefore important to check the output,
rather than assume that a script which finishes was successful.

If one of the processes is ended by the system, most often because it ran out of memory, then `WorkerDied` is reported. This names the signal received and the location of the
logs, `firefly_runs/<planet>/worker_logs/`.
