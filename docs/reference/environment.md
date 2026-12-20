# Environment variables

Every environment variable Firefly reads, found by searching the package for `os.environ`.

## You set these

| Variable | Effect |
|---|---|
| `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS` | Set all three to `1` **before starting Python** when `nprocs` is above 1. Firefly warns if neither `OPENBLAS_NUM_THREADS` nor `OMP_NUM_THREADS` is set. They cannot be set from inside the run, because numpy has already been imported |
| `NO_COLOR` | Any non-empty value: no colour, rules or firefly in a terminal |
| `FIREFLY_PLAIN` | Any non-empty value: the same |
| `FIREFLY_THEME` | `light` or `dark`: which firefly colour to use; otherwise `COLORFGBG` is read, else dark |
| `COLORFGBG` | Read, never set: the `foreground;background` hint some terminals provide; a background of 7 or 15 is light |
| `FIREFLY_EXAMPLES` | The scripts in `examples/` only: the root of their work folders (default `~/firefly-examples`) |

## Firefly sets these (and puts them back)

| Variable | Why |
|---|---|
| `PYTHONWARNINGS` | The three hidden third-party warnings are also hidden in the worker processes; the previous value is restored |
| `TQDM_DISABLE` | Set to `1` while Firefly draws its own progress; restored |
| `FIREFLY_EXPOSURES` | A JSON map of filter index to exposure and sub-exposure count, how long-cadence Kepler and K2 exposures reach the TransitFit workers; removed afterwards. Not for users |

## Not environment variables, but similar

- `firefly.archive.ARCHIVE_FIRST_TIMEOUT` (1800 s) is how long the first archive refresh waits when there is no cached copy; test
  drivers lower it.
- The pinned TransitFit is chosen by `pyproject.toml`, not by an environment variable.
