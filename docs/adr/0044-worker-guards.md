# 0044: Firefly sets up its worker processes itself: no `__main__` guard and no BLAS variables for the user

- Status: **Proposed** (2026-12-20): the failure without the guard is reproduced; the hang the BLAS variables were meant to prevent is **not**; the acceptance test below was written before the code
- Date: 2026-12-20

## Feature
A fit with `nprocs` above 1 asks two things of the user at present (README, `docs/install.md`, `firefly/retrieval.py::check_threads`):
1. call `firefly()` from a script under `if __name__ == '__main__':`, because on macOS and Windows a worker process starts by importing the user's script again, so without the guard every worker runs the whole pipeline and the pool fails;
2. start Python with `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1`, or Firefly prints a warning that the workers may hang.

The owner asked that Firefly do both itself. The proposal is to do them where Firefly already stands between the user and TransitFit's pools (`firefly/workers.py`, `PoolProxy`, ADR 0038), for the length of a pool and no longer.

## What was measured (2026-12-20; `~/DEV/firefly-runs/guard_1220/exp.py`)
A real small TransitFit retrieval with two workers (the driver of `tests/test_console_acceptance.py`: six synthetic curves, `nlive` 60), run in a plain subprocess with no BLAS variable in the environment, on the 0.34.2 code, macOS (arm64), Python 3.11, numpy 2.4.6 (which uses Apple's Accelerate, not OpenBLAS), 10 cores.

| Run | Result |
|---|---|
| spawn, with the guard, no BLAS variables | completed in 46 s, no hang |
| fork, with the guard, no BLAS variables | completed in 40 s, no hang |
| **spawn, no guard** | **failed in 5 s**: `RuntimeError: An attempt has been made to start a new process before the current process has finished its bootstrapping phase`, seen by Firefly as `WorkerDied` (both workers exited with code 1) |

So the guard failure is real and the fix is needed. **The hang that the BLAS variables were introduced for could not be reproduced**: the earlier report (a fit of forked TransitFit workers at 0% CPU for 20 to 35 minutes, fixed by the variables) was on another setup, and its cause "was assumed, not isolated" (the `firefly-verify-fit` skill). A separate test of eight spawned workers multiplying 1500 by 1500 matrices showed the same wall time (1.0 s) with and without the variables here. `threadpoolctl` (a dependency of scikit-learn, which Firefly already requires) reports no BLAS library for this numpy, so it cannot limit Accelerate; Accelerate reads `VECLIB_MAXIMUM_THREADS`, which the README never mentioned.

## Scientific basis
None: this is process management. Python's `multiprocessing` documentation describes the safe importing of the main module and `if __name__ == '__main__'` ("Programming guidelines", read as part of the standard library, not quoted here); the mechanism used below was read in the installed `multiprocessing/spawn.py` (`get_preparation_data` puts `init_main_from_name` or `init_main_from_path` in the data sent to a new process, and `_fixup_main_from_*` imports the main module from it). No paper was used. Not read: any report of the cause of the BLAS hang.

## Acceptance test (written before the code)
- **G1.** The driver of the acceptance test without the guard, under spawn and with no BLAS variable, **completes** (exit 0, the folded results written, no `bootstrapping` error), where it fails now. With the guard it completes as before, under spawn and under fork.
- **G2.** A worker started by a Firefly pool has `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` equal to 1 when the user had set none of them, under spawn and under fork; a value the user did set is not changed.
- **G3.** After the pool is closed or terminated the parent's environment and `multiprocessing.spawn.get_preparation_data` are exactly what they were (also when the map raises `WorkerDied`).
- **G4.** A run whose `detrending_list` holds an object defined in `__main__` keeps the import of the main module (the guard is then still needed, and the docs say so), because a worker could not unpickle the object otherwise.
- **G5.** The `Warning: nprocs > 1 but OPENBLAS_NUM_THREADS ...` line is no longer printed; with `nprocs=1` nothing changes (the dry run of `validation/scoreboard/dry_run.py` and `post_process_compare.py` against a snapshot of 0.34.2: identical for `nprocs=1`, and for `nprocs=8` different only by the removed line; the comparison shown able to fail).
- **Mutation checks:** remove the patch of `get_preparation_data` (G1 must fail), remove the environment step (G2 must fail), remove the restore (G3 must fail), remove the `__main__` check (G4 must fail).
- **Not tested, and not claimed:** that limiting the BLAS threads prevents the hang of the earlier report. The limit is protective only; no run here shows the effect.
**Wrong if:** G1 fails (the guard is still needed), or a run that worked with the guard now fails or gives a different fit.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **While a Firefly pool exists, `multiprocessing.spawn.get_preparation_data` is wrapped to drop `init_main_from_name` and `init_main_from_path`**, so that a spawned worker does not import the user's script | The workers need only TransitFit's and Firefly's modules, which are importable. Interactive sessions and notebooks, which have no `__main__.__file__`, already work this way. The patch is restored when the pool is closed or terminated | Switching the start method to `fork` (unsafe on macOS with its system libraries, the reason Python moved to spawn in 3.8, and a global change to the user's process); removing `__main__.__file__` (changes what the user's script sees) |
| **Keep the main import when `detrending_list` has an object defined in `__main__`** (G4) | Such an object is pickled by reference to `__main__` and would not unpickle in a worker that did not import it | Always dropping the import |
| **Set the four BLAS variables to 1 for the pool's workers, unless the user set them**, and call `threadpoolctl.threadpool_limits(1)` in the worker's initializer for BLAS libraries it can see | A spawned worker reads the variables when it imports numpy, so the parent's environment at the moment of the spawn is enough; a forked worker has loaded its BLAS already, so the limit has to be applied inside it. `VECLIB_MAXIMUM_THREADS` is added for Accelerate | Setting them at import of `firefly` (too late for numpy already imported, and changes the user's process for every use of Firefly) |
| **Remove the warning of `check_threads`** | It asked for something Firefly now does | Keeping it |
| Documentation (`install.md`, README, troubleshooting) says the guard and the variables are no longer needed, and that a script that defines its own detrending models in `__main__` still needs the guard | It was the user's complaint | |

## Expected behaviour
`firefly('wasp43b', nprocs=8)` in a bare script, run as `python run.py` with nothing set, fits as it does with the guard. Nothing about a run with `nprocs=1` changes. The version is 0.35.0 (`feat:`: a requirement of the user is removed, and one console line with it).

## Verification
G1 to G5 by tests and a real run under spawn; the real-run comparison is a regression check on our own output, with no independent data. Run-to-run scatter of the retrieval is not needed here: G1 asks that it completes, and the existing acceptance tests that the output is as before.

## What would make this wrong
- A worker that needs something from `__main__` that Firefly does not know about (a custom callable a user passes in some other way): it would fail at unpickling, with the error naming `__main__`. G4 covers the one route Firefly has.
- Windows, where spawn is the only method: the patch is the same function but was not run there.
- The BLAS limit slowing a step that gained from threads in the workers (not measured; the sampler is single-threaded per worker by design).
