# Environment variables

Every environment variable Firefly reads, found by searching the package for `os.environ`.

## You set these

| Variable | Effect |
|---|---|
| `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` | Optional. Any of them that is set is left as it is; Firefly sets the others to 1 for its worker processes (see below) |
| `NO_COLOR` | Any non-empty value: no colour, rules or firefly in a terminal |
| `FIREFLY_PLAIN` | Any non-empty value: the same |
| `FIREFLY_THEME` | `light` or `dark`: which firefly colour to use; otherwise `COLORFGBG` is read, else dark |
| `COLORFGBG` | Read, never set: the `foreground;background` hint some terminals provide; a background of 7 or 15 is light |
| `FIREFLY_EXAMPLES` | The scripts in `examples/` only: the root of their work folders (default `~/firefly-examples`) |

## Firefly sets these (and puts them back)

| Variable | Why |
|---|---|
| `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` | Those the user did not set, to `1`, from the first worker pool of a run until the last is closed, so that a spawned worker limits its BLAS threads when it imports numpy ([ADR 0044](../adr/0044-worker-guards.md)) |
| `PYTHONWARNINGS` | The three hidden third-party warnings are also hidden in the worker processes; the previous value is restored |
| `TQDM_DISABLE` | Set to `1` while Firefly draws its own progress; restored |
| `FIREFLY_STATUS`, `FIREFLY_SLOTS` | Set by a [`Queue`](../guide/queue.md) for the process of a planet: the file for the text of its status line, and the folder, number and user of the cores that the planets share. Not meant to be set by hand |
| `FIREFLY_OUTCOME` | Set by a [`Queue`](../guide/queue.md) for the process of a planet: the file in which the run writes how it ended. Not meant to be set by hand |
| `FIREFLY_EXPOSURES` | A JSON map of filter index to exposure and sub-exposure count, how long exposures (Kepler and K2 long cadence, and the `exposure` of your own curves) reach the TransitFit workers; removed afterwards. Not for users |

## Not environment variables, but similar

- `firefly.archive.ARCHIVE_FIRST_TIMEOUT` (1800 s) is how long the first archive refresh waits when there is no cached copy; test
  drivers lower it.
- The pinned TransitFit is chosen by `pyproject.toml`, not by an environment variable.
