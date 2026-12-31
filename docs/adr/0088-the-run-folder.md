# 0088: The run folder is called firefly_runs

- Status: Proposed
- Date: 2026-12-31

## Feature
Firefly writes what it downloads and fits to `firefly/` in the directory it is run from. This is the name of the package: in a clone of the repository the two are mixed, a folder of
that name elsewhere can be imported in place of the package, and what is output cannot be ignored by git without ignoring the code. The folder is renamed to `firefly_runs/`.

## Scientific basis
None: this is a name, and no paper bears on it.

## Acceptance test (written before the work)
1. A real fit in an empty directory leaves `firefly_runs/` there and nothing else.
2. A test finds no place in the package (outside `firefly/transitfit`) which still writes to or reads from the old folder, and fails when one line is put back.
3. `dry_run.py` shows what a fit is given to be unchanged apart from the folder's name, and the quick and slow tests pass.

## Decisions
- **`firefly_runs/`**, the owner's name for it (2026-12-30), in every place where the old one was: fits, queues, radial velocities and the caches in `data/`.
- **The old folder is not read.** The owner does not keep shims for earlier layouts. The changelog says to rename it, which keeps the caches, among them HST reductions which take hours.
- **Saved runs read by the scripts in `validation/`** keep the name they were written with; only the two harness scripts, which run the current code, are changed, and `validation/injection/inject.py`, which both reads saved runs and makes new ones.
- This changes where output is, so it is marked breaking: 0.75.0.

## Expected behaviour
Results, zips, plots and caches appear below `firefly_runs/`. Their names inside it, and the contents of each zip, are as before.

## Verification
By the criteria above. Scripts of users which read `firefly/...` need that name changed; this cannot be checked here.

## What would make this wrong
A path written by the bundled TransitFit relative to the working directory, which a search of Firefly's own code would not show. Criterion 1 would find it.
