# 0068: The defaults are the settings that are tested: `nlive` 800 and as many processes as the machine has room for

- Status: **Accepted by the owner's decision, 2026-12-23** ("skip the test and just use those defaults for now. They seem a good trade off in accuracy and speed"); criteria 1 and 3 were not run
- Date: 2026-12-23

## Feature
`firefly('<planet>')` with nothing edited is what this project is judged by, but two of its defaults are not those of our runs. `nlive` is 2000, a value from before the rewrite with which no run in our records was made; the runs were made at 800 or below. `nprocs` is 1, where they had 8, so a user's batches are sampled one after another. The owner asked for both on 2026-12-23.

## Scientific basis
No paper was read for this. The dynesty documentation's advice of about 10 live points per dimension for slice sampling (read before; CLAUDE.md, `docs/guide/sampler.md`) asks for 250 for the 25 parameters that a batch has at most (`max_batch_parameters`). 400 to 800 converged in our runs and 50 did not. **That 800 gives what 2000 gives has never been compared**, which is what the acceptance test is for.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| `nlive=800` | Three times the advice for the largest batch; what every acceptance run used | 2000 (about 2.5 times the time, since that grows in proportion); 400 (some runs converged with it, too few to rest on) |
| `nprocs=None`: the cores this process may use less 2, at least 1 and at most 8 | Two cores are left for the user's own work. 8 is the most that was tested, and each process holds the curves and samples of its batch in memory | All cores; no upper limit |
| `None` means 1 where worker processes could break a run that works today: a detrending model defined in the user's own script (it still needs the `__main__` guard, ADR 0044), and a call from inside a worker process of the user's, which may have no children | A new default must not turn a script that works into one that fails | Raising an error there |
| A number that is given is used as it is | | |
| The run says how many, as it does now (`nlive 800, 8 processes`), and `variables.txt` records the number that was used and not `None` | A run must say what it was | |

## Acceptance test (written before the code and the run)
1. **WASP-43 b at `nlive` 2000**, on the same 32 curves (`seed` 1), code (0.52.0) and processes as the run at 800 of ADR 0065 (a/R\* 4.858 +- 0.045, i 82.20 +- 0.19, Rp/R\* 0.15749 +- 0.00053): the medians of a/R\*, i, b and Rp/R\* differ by less than 0.5 of the errors of the run at 800, and each error by less than 25%. **If not, the default of `nlive` does not change.** The times of both are given.
   (Added before the run: criterion 3 is made on the same planet and curves with the new defaults, so there is a second run at 800, which says how far two runs with the same settings are apart.)
   One pair of runs shows no more than that the two are close for a planet that is well measured.
2. `nprocs=None` gives cores less 2 within 1 to 8, for 1, 2, 4, 10 and 64 cores; it respects a limit on the cores a process may use where the system tells it; and 1 in the two cases above. A given number is not touched.
3. A script without a `__main__` guard that calls `firefly()` with nothing set runs through a real small retrieval (the terminal tests of ADR 0038 and 0044 do that with a number given).
4. What TransitFit is given does not change but for these two numbers (dry runs).
5. Mutations of the bounds, the two exceptions and the record fail a test.

## Results (2026-12-23)
1. **Not run.** The owner decided to use the defaults without the comparison. So it is not known whether 800 and 2000 give the same values and errors; the two scripts that would tell are in `~/DEV/firefly-runs/defaults_1223`.
2. **Met** (`tests/test_default_processes.py`).
3. **Not run** as written. What it would show is covered in parts: the terminal tests run a real retrieval with a number of processes given and no guard, and `None` becomes such a number before anything is started.
4. **Met:** the dry runs of WASP-43 b and WASP-4 b against 0.53.0 differ in `nlive` (2000 to 800), `n_procs` (1 to 8) and the line that says so, and in nothing else.
5. **Met:** 8 mutations, all caught.

## Expected behaviour
On a machine with 10 cores: `Passing 126 curves in 1 filter to TransitFit: nlive 800, 8 processes.`

## What would make this wrong
A planet whose posterior 800 points explore less well than 2000: shallow ones are the likeliest, and the pair of runs is of a deep one. HD 3167 b's two runs at 800 were 0.2 apart in a/R\* with errors of 0.5 (ADR 0065). A machine with many cores and little memory: `nprocs` is then to be given.
