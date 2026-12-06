# Plan: object-oriented rewrite of Firefly

Status: done; legacy code archived. See `docs/adr/0001-object-oriented-rewrite.md`. Branch `feature/oop-rewrite`, worktree
`~/DEV/firefly-oop`, based on `feature/transitfit-git-source` (PR #17), because the
rewrite needs the new TransitFit pin.

## Goal

Same behaviour, organised so that new missions, outputs and options are easy to add.
No behaviour changes and no bug fixes during the port. Bugs found on the way go in a
"fix after parity" list and are fixed in separate commits afterwards.

## What "identical" means

Only Firefly's side is checked. TransitFit is replaced by a recorder, so no fits are
run (they are also unseeded, so two runs of the old code would not match).

The old and new code are identical when, for the same inputs:

1. TransitFit receives the same arguments and byte-identical input files (data paths,
   priors, filters, every split curve).
2. Given the same TransitFit output folder, both produce the same tables, text files,
   plots and archive contents.
3. Errors behave the same: same exit messages and same exception archiving.

## Layout while porting

| Path | Contents |
|---|---|
| `legacy/firefly_legacy/` | Frozen copy of `firefly/`. Only the folder is renamed. A checksum test pins it to its source commit. If PR #17 changes `firefly/`, recopy. |
| `firefly/` | Ported in place. At every step it is a working mix of new classes and old functions. |
| `tests/parity/` | Runs legacy and new side by side. |

Legacy is not packaged: the wheel file list must not gain `firefly_legacy`.
`firefly/data` is 10 MB, so copying it is fine. Parity runs happen under
`~/DEV/firefly-runs/parity/`.

## Public API: unchanged

`firefly`, `priors`, `tess`, `tess_candidate`, `gen_tess`, `plot_epoch`, `oc`,
`oc_fold`, `mast` and `discover` keep their names and signatures, as thin wrappers
over the classes. `main.py`, `run.py`, `runray.py` and the notebook were later found moved to `legacy/`.
`firefly._archive.ARCHIVE_FIRST_TIMEOUT` (used by test drivers), `_archive.exo_nasa`
(read by `_jwst.py`) and the functions `tests/test_archive.py` patches stay reachable.

## Structure as built

See the Layout table in `CLAUDE.md`. Differences from the first proposal:
`priors` became `prior_builder.py` (a `priors` module would clash with the function),
`results.py`, `discovery.py` and `paths.py` were added, plotting is a package of
functions, and the old modules remain as old names. The proposed function-by-function
mapping was followed.

## Parity harness (built first, before any porting)

1. **Recorder.** Replace `run_retrieval` in each package. It copies the input files,
   records the arguments, writes a canned TransitFit output folder, and returns, so
   post-processing runs too.
2. **Canned outputs.** Small fixtures shaped like `Complete_results.csv`, the
   detrended curves and the folded plots, for one filter, two filters and TTV.
   Generated once; the synthetic data in `test_transitfit_compat.py` is enough.
3. **No live services.** Cached archives and light curves; MAST queries replayed from
   recordings.
4. **Determinism.** Seed `random` and `numpy.random` before each run (both paths call
   `random.sample`). Normalise paths and timestamps.
5. **Compare.** CSV and text exactly, zip contents by member, plots by image data.
6. **Cases.** TESS, JWST, joint, `curve_sample < 1`, `fit_ttv=True`, a forced
   exception, and bad arguments.
7. **Pure functions.** Call old and new with the same inputs.
8. **Prove the harness.** Run legacy against legacy (must pass), then against a
   deliberately altered copy (must fail).

Paths the harness cannot cover (for example `mw`, which needs `mw_plot`, and
interactive prompts) are listed in the parity report as unverified.

## Order of work

0. Copy legacy, build the harness.
1. Leaf helpers.
2. `ArchiveCatalog`.
3. `PriorBuilder`.
4. Missions.
5. `CurveSet`.
6. Retrieval classes.
7. Results and plotting.
8. `FitConfig`, `RunArchiver`, facade.

Run unit and parity tests after every step.

## Retiring the old code (after sign-off)

1. Tag the last pre-rewrite commit.
2. Store `legacy/firefly_legacy.tar.gz`, have the harness extract it into the run
   folder, and make the checksum test hash the archive. Parity stays runnable.
   (Saved plot fixtures would be tied to one matplotlib and freetype version.)
3. Fix the bugs listed in `tests/parity/README.md`, one commit each, recording which
   parity cases are then expected to differ.

## Watch out for

- `tests/test_transitfit_compat.py` only scans `firefly/*.py` and bare-name calls.
  Make it search subfolders before moving the TransitFit calls.
- Use raw strings for docstrings containing LaTeX.
- The main checkout's `.venv` is an editable install used by running fits. The
  worktree needs its own venv.
