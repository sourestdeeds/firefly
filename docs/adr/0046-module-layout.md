# 0046: A clearer layout of the package: `console/`, `utils/` and `analysis/`

- Status: **Accepted for step 1** (2026-12-20): `console/` built and shown to change nothing (Results); steps 2 and 3 (`utils/`, `analysis/`) built 2026-12-21, see their section
- Date: 2026-12-20

## Feature
`firefly/` holds twenty modules side by side, with `retrieval.py` at 1,272 lines. What belongs together is not together: the way a run looks is spread over `console.py` (852 lines), `styling.py`, `flicker.py` and `results_block.py`; small helpers (`plural`, `clock`, `ranges`, the binning of the density plot) live inside whichever module needed them first, so that `console.py` imports `curves` and `ephemeris.py` imports `prior_builder`. The owner asked (2026-12-20) for a `console/` folder, a `utils/` folder, and room for an `analysis/` folder for the checks that run before a fit (ADR 0045 and the pre-flight report). This is a restructuring: **it changes no behaviour, no output and no public name**, and no paper applies.

## The layout
```
firefly/
  __init__.py, config.py, auto_retrieval.py     the public entry
  console/    how a run looks: __init__ (the stateful part: console, the pinned line, rules, the spinner, TransitFit's output),
              messages (the sentences and tables built from data), styling, flicker, results_block, workers
  utils/      small things with no Firefly imports: paths, binning, text helpers (plural, ranges, clock), download retry, seeded random
  analysis/   what is computed on the light curves: ephemeris, alignment, and (new) the pre-flight checks of ADR 0045
  missions/   as now          plotting/   as now
  top level   runner, retrieval, results, curves, archive, discovery, prior_builder, ephemeris_source, supersample
```
The layering rule, which a test enforces: **`utils` imports nothing from Firefly; `console` imports only `utils`** (and its own files); `analysis` may import `utils` and `curves`; nothing below imports `retrieval`, `runner` or `auto_retrieval`.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **`console` becomes a package whose `__init__` is the old module's stateful part**, with the pure sentence builders moved to `console/messages.py` and re-exported from `__init__` | The tests, the validation tools and the rest of the package use `firefly.console.say`, `stage`, `waiting`, `console`, `pinned`, `_terminals` and so on, and **patch** `console`, `pinned`, `_terminals`, `_main` on the module (`monkeypatch.setattr(look, 'console', ...)`). The functions that read that state must therefore stay in the module that is patched; a patch of the package's attribute would not reach a submodule's globals. The pure builders (`match_line`, `plural`, `tess_found_line`, `sector_ranges`, `jwst_found_line`, `sector_of`, `quality_mask_line`, `curve_table`, `clock`, `sampler_text`) have no state, so they move and are re-exported | Splitting the stateful code into several files (the tests would patch names the code no longer reads); a shim module `firefly/console.py` beside a package (two homes for one thing) |
| `styling.py`, `flicker.py` and `results_block.py` move into `console/` | They are the console's parts and nothing else imports them (`retrieval.py` imports `results_block`) | Leaving them at the top |
| **`workers.py` moves into `console/`** (the owner's decision, 2026-12-20; I had proposed leaving it at the top) | It makes what a worker process prints quiet and counts the batches for the status line, and it sits between TransitFit's pools and the terminal; the guards of ADR 0044 live in the same file because they are set up on the same pool. The file imports only the standard library at the top and the console lazily, so the layering rule holds | Leaving it at the top, as process management (the first proposal) |
| `retrieval.py` is left alone | ADR 0029 step 5 deletes `TessRetrieval`; splitting the file before that would only add churn | Splitting it now |
| The public API does not change: `from firefly import firefly, priors, mast, tess, tess_candidate, gen_tess, oc, oc_fold, reduce_hst`, `firefly.console`, `firefly.missions`, `firefly.config` | Every user and every tool keeps working | |
| Moved modules' importers are changed in the same pull request (tests, validation, docs, `CLAUDE.md`'s layout table); **no module is left behind as a re-export of its old place** | The project rule is no legacy shims | |
| Each step is its own pull request, a `refactor:` with no version bump | The harness shows a step changed nothing; one big move would not | |

## Acceptance test (written before the move)
For every step, in a worktree against a frozen snapshot of 0.35.0 (`~/DEV/firefly-snap-035`):
- **L1.** The dry run (`validation/scoreboard/dry_run.py`: priors, curves, TransitFit options, fitting mode and the console up to the fit) for WASP-43 b, WASP-4 b and TrES-2 b gives **no difference** in four settings: default, `nprocs=8`, `fit_ttv=True`, `auto=False`. The comparison is shown able to fail (a line of the console changed on purpose is reported).
- **L2.** `post_process_compare.py` (what a finished run leaves behind) is identical to the snapshot's.
- **L3.** The whole quick suite passes, and the slow console and worker tests (`tests/test_console_acceptance.py` in a real pseudo-terminal under spawn and fork, and the killed-worker test) pass: they are what shows the display unchanged.
- **L4.** A new test, `tests/test_layout.py`, keeps the layering rule (an AST scan of the imports) and the names that were public: every name that `firefly.console` offered before is still there. **Mutation checks:** an import of `curves` at the top of `console/messages.py`, and a deleted re-export, each fail the test.
- **L5.** The documentation builds with `-W`, and the layout table of `CLAUDE.md` and the development page agree with the tree.
**Wrong if:** any of L1 to L3 differs from the snapshot in anything but a path.

## Order
1. `console/` (this ADR's step 1).
2. `utils/`: the small helpers gathered, each with its own test; `curves.ranges` and `console.plural` and `console.clock` move here and `console/messages.py` stops importing `curves`.
3. `analysis/`: `ephemeris.py` and `alignment.py` move; `ephemeris.py` stops importing `prior_builder` (what it takes from it, the transit-shape helper, moves to `utils` or is passed in); then the pre-flight checks of ADR 0045 are added there.

## Expected behaviour
Nothing a user sees changes. For the code: `console.py` loses its ten pure functions to `messages.py` and the package gains a place for each part of the display.

## Verification
By L1 to L5. A dry run does not see the sampler or the likelihood, which a move of display code cannot touch; the real-terminal tests are what cover the display.

## What would make this wrong
- A name that something outside the repository imports from a module that moved (`firefly.styling`, `firefly.flicker`, `firefly.results_block`, `firefly.workers`): these were never public (the README and the documentation name none), so they move.
- State that the tests patch but a moved function reads: the reason for the first decision above; L3 would show it.

## Steps 2 and 3 as built (2026-12-21, `refactor:`, no version bump)
- **Step 2, `utils/`:** `paths.py` and `binning.py` moved; `text.py` has `plural`, `clock` (from the console's messages, which offer them as before) and `ranges` (from `curves.py`); `rng.py` has `seeded_random` (from `retrieval.py`). `console/messages.py` no longer imports `curves`.
- **Step 3, `analysis/`:** `ephemeris.py` and `alignment.py` moved. The only thing that tied `ephemeris.py` to the prior builder was two lengths in metres, now `utils/constants.py`. The pre-flight checks are a separate feature with an ADR of their own.
- **The rules a test keeps** (`tests/test_layout.py`): `utils` imports nothing from Firefly, in a function either; `analysis` and `console` import only `utils` (and their own files).
- **Not done: a shared download-retry helper**, which the layout above names. The five retry loops (TESS query and download, Kepler, CHEOPS query and download) differ in their waits, their messages and what they raise, so sharing one would change what a user sees; it needs its own decision.

## Results of step 1 (2026-12-20, `refactor:`, no version bump)
Built: `firefly/console/` with `__init__.py` (the stateful part of the old `console.py`), `messages.py` (ten pure builders, re-exported), `styling.py`, `flicker.py`, `results_block.py` and **`workers.py`** (moved in on the owner's instruction; I had proposed leaving it at the top level). The old `firefly/console.py`, `styling.py`, `flicker.py`, `results_block.py` and `workers.py` no longer exist.

| Criterion | Result |
|---|---|
| **L1** dry run, four settings, three planets, against the frozen 0.35.0 snapshot | **Met.** Default, `nprocs=8`, `fit_ttv=True` and `auto=False` for WASP-43 b, WASP-4 b and TrES-2 b: 0 of 3 planets differ in each. The first comparison of the default setting reported WASP-43 b as differing, in one line only: the wrapped path `<run>/firefly/WASP-43 b/quick_plots` broke at a different place because the output folders had names of different lengths (`base_default`, `new_default`); rerun in a folder of the same length (`post_default`) the three are identical. The comparison **can fail**: the default setting of the snapshot against the 8-process runs of the new code is reported as 3 of 3 differing, with the `Passing ... 8 processes` line |
| **L2** what a finished run leaves behind (`post_process_compare.py`, the WASP-4 b run, snapshot against the tree) | **Met**: identical |
| **L3** the quick suite and the slow console and worker tests | **Met**: 779 quick tests; the slow ones (the real retrieval in a pseudo-terminal under spawn and fork, the killed-worker tests, the no-guard run, the TransitFit compatibility fits): 7 passed (the 76 console, worker and console-acceptance tests of the first form of this step also passed) |
| **L4** `tests/test_layout.py` | **Met** (11 tests: every name `firefly.console` offered is still there; the pure parts, now including `workers.py`, import nothing from Firefly at the top; a patch of the console's state reaches the functions that read it; the old top-level files are gone). **Two mutations caught**: an import of `curves` at the top of `messages.py`, and a dropped re-export |
| **L5** documentation builds with `-W`; `CLAUDE.md`'s layout table and the development page agree with the tree | **Met** |

What it showed on the way: the tests patch `console`, `pinned`, `_terminals` and `_main` on the module, so the stateful functions had to stay in the module that is patched (the first decision). `retrieval.py` imported `results_block` with `from . import ...`, which a search for `firefly.results_block` missed; the test suite found it at once.
