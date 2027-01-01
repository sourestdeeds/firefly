# Firefly: project context

**Goal (owner, 2026-12-10): `firefly('<planet>')`, with nothing hand-edited, fits the planet accurately.** Judge a change by whether it moves fits closer to published values. The plan is in `docs/roadmap.md`.

Firefly fits transit light curves (TESS, JWST, HST, Kepler, K2, CHEOPS and the user's own) with a bundled copy of TransitFit. On PyPI as `firefly-transitfit`, imported as `firefly`; an announced release is planned for mid-January 2027, with whatever version `main` has then (0.80.0 was used on the way).

## Skills: load the one the task needs

| Skill | For |
|---|---|
| `firefly-layout` | where things are in the code, adding a telescope, tests |
| `firefly-decisions` | why the defaults and priors are what they are; read before changing one |
| `firefly-release` | finishing a change: docs, changelog, version, refactors, writing style, the blog |
| `firefly-verify-fit` | running a fit and judging whether it is right |
| `firefly-maintain` | environment, TransitFit, known problems |
| `firefly-literature` | finding, reading and recording papers |
| `firefly-data-pipeline` | a data source |
| `firefly-astropy`, `astropy` | times, positions, FITS, MAST |
| `transit-astrophysics` | what the fitted numbers mean |

## A new feature

Before code: an ADR in `docs/adr/` (from `template.md`, indexed in `README.md`), with its acceptance test, based on papers. Look in `docs/literature.md` first and add every paper read to it.
Check the plan, each finished piece and the whole change with the advisor, where one is available. Keep scripts and scratch files outside the repo.

## Running and judging fits

- Run fits from a scratch folder outside the repo, as they write `firefly_runs/` where they are started, with `python -I`. Long fits run from a frozen snapshot (`git worktree add --detach ~/DEV/firefly-snap-<name> <sha>`), in `~/DEV/firefly-runs/<name>`.
- **Heavy runs only from 00:00 to 09:00 local time** unless the owner says otherwise.
- An exit code of 0 proves nothing: `firefly()` catches exceptions. Grep the log for `Traceback` and look at the plots.
- Write the acceptance test before the runs; report criteria as met or not met as written. A change judged on one set of injections is judged again on another. One run proves little for a shallow planet.
- Cite only numbers read from a paper's text, check arXiv ids, and say when a choice has no published support. Say what was not verified.

## Git and publishing

- Work on a branch. Merge what is ready by pull request (`gh api`, merge commit) once its checks have been read; parse changed scripts and read output files first.
- Stage named files only, **never `git add -A` or a folder, and never `git stash`**. No `Co-Authored-By` or "generated with" lines.
- A feature raises the minor version and a fix the patch; a change a user can see adds to `CHANGELOG.md` and updates the docs in the same pull request (`firefly-release`).
- Do not tag or release unless asked: a GitHub release `v<version>` uploads to PyPI.
