# Environment variables

Some aspects of Firefly are controlled by environment variables, rather than by arguments. None of these need to be set for normal use.

## Set by the user

| Variable | Effect |
|---|---|
| `NO_COLOR` | Turns off the colours, lines and firefly in the console, if set to any value |
| `FIREFLY_PLAIN` | The same as `NO_COLOR` |
| `FIREFLY_THEME` | Set to `light` or `dark` to suit the background of the terminal. If this is not given, `COLORFGBG` is used, and otherwise `dark` |
| `FIREFLY_COLOURS` | Set to `warm` for the status line to go slowly round white, yellow, orange and red, moving from left to right |
| `COLORFGBG` | Provided by some terminals to describe their colours. A background of 7 or 15 is treated as light. This is only read by Firefly, and never changed |
| `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` | The number of threads used by the numerical libraries. Any which are set by the user are left unchanged |
| `FIREFLY_CACHE` | The folder of downloads which are shared between run folders (the exoplanet archives and the limb darkening files). The default is `.firefly` in the home folder, on every system. With `off`, each run folder downloads its own |
| `FIREFLY_EXAMPLES` | Where the scripts in `examples` save their output. The default is `~/firefly-examples` |

## Set by Firefly

The following are set while a fit is running, and restored or removed afterwards. They should not be set by hand.

| Variable | Purpose |
|---|---|
| `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` | Set to 1 for each process, unless the user has already chosen a value, so that the processes do not compete with each other ([ADR 0044](../adr/0044-worker-guards.md)) |
| `PYTHONWARNINGS` | Hides three harmless warnings from other packages in each process |
| `TQDM_DISABLE` | Set to `1` while Firefly displays its own progress |
| `FIREFLY_CHAINS` | Tells the processes of TransitFit that the run uses `sampler='chains'` |
| `FIREFLY_EXPOSURES` | Passes the length of each exposure to the processes of TransitFit |
| `FIREFLY_STATUS`, `FIREFLY_SLOTS` | Used by a [`Queue`](../guide/queue.md) to follow the progress of each planet, and to share the cores between them |
| `FIREFLY_OUTCOME` | Used by a [`Queue`](../guide/queue.md) to find out how each fit ended |

## Related settings

- The first time an archive is downloaded, Firefly will wait up to 1800 seconds for it. This can be changed with `firefly.prior.archive.ARCHIVE_FIRST_TIMEOUT`, which was `firefly.archive.ARCHIVE_FIRST_TIMEOUT` before version 0.68.0.
- The version of TransitFit is set in `pyproject.toml`, and not by an environment variable.
