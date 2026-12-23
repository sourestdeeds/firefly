# The `firefly()` function

This page is generated from the docstring of `firefly()`, which is the one source of the argument reference: every field
of `firefly.config.FitConfig` has an entry here (a unit test checks it). The defaults are in the signature.

```{eval-rst}
.. autofunction:: firefly.firefly
```

## Defaults that depend on the missions

Some defaults are `None` in the signature and resolved from the missions in the fit
(`FitConfig.resolve()`; the rules are attributes of the mission classes):

| Argument | TESS alone | Any other mission or mix |
|---|---|---|
| `detrending_limits` | `[[-1000, 1000]]` (raw flux in e⁻/s) | `[[-1, 1]]` (curves divided by their median) |
| `error_scaling` | ignored, with a note | `True`: a fitted jitter per curve, limits `[1e-7, 1e-2]` |
| `ldtk_uncertainty_multiplier` | 1 | 10 when JWST or HST is in the fit, 1 otherwise |
| `fit_eccentricity` | never fitted unless `True`: the result is converted to NASA's orbit where it is significant and matters ([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)), circular otherwise ([ADR 0039](../adr/0039-eccentricity-in-tess-only-fits.md)) | circular unless the NASA eccentricity exceeds 2.45 times its error ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)) |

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

- An invalid `curve_sample`, an unknown mission or `'external'` without `external_curves` (or the reverse) raises
  `SystemExit` before anything is archived.
- An entry of `external_curves` that is not valid raises `ValueError` naming the entry, before any download.
- **An error while fitting does not raise.** The traceback is printed and the run is zipped to `firefly/Exception/`, so check
  the output and not the exit code.
- A worker process that is killed (out of memory, or a signal) raises `WorkerDied`, naming the signal and
  `firefly/<planet>/worker_logs/`, instead of waiting for ever (0.34.1).
