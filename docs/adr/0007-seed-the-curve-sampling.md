# 0007: Seed the curve sampling

- Status: Accepted
- Date: 2026-12-07

## Feature
`firefly(..., seed=...)` makes a run choose the same curves again. With
`curve_sample` below 1, the curves are drawn at random, so two runs fit different
curves: the WASP-43 b comparisons of 2026-12-06 could not be repeated, and the old
report's "seed 43" was in a driver script, not in the code.

## Scientific basis
None: this is reproducibility, not a new method. No published method applies.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| `CurveSet` takes a `seed` and draws from its own `random.Random(int(seed))` | The choice of curves then does not depend on anything else that draws from Python's `random` | Seeding the global generator once at the start: rich draws from it the first time it prints, which changed the choice between runs in a test |
| `Retrieval.fit` calls `random.seed(int(seed))` just before TransitFit | TransitFit's `check_batches` trims curves to equal batch sizes with the global `random` | Leaving that unseeded, which would make the final set of curves differ |
| `int(seed)` | Python 3.11 rejects a numpy integer seed | |
| The seed is written to `variables.txt` and the failure record | A run states what it used | |

## Expected behaviour
`seed=None` (the default) leaves everything as before. With a seed the same planet,
settings and archive pick the same curves. **The nested sampling is not seeded:**
TransitFit 4.3.0's `run_retrieval` has no seed or `rstate` argument (searched its
source), so two runs with one seed still give slightly different fits. The note in
the docstring says so.

## Verification
Tests: the same seed gives the same curves, and another gives different ones, even
with other code drawing from `random` in between; a numpy integer seed works; no seed
changes no global state. Parity ignores the new `seed=` line of `variables.txt`, and a
test checks that the line is present.
