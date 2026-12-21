# Development

This page is intended for those who change Firefly. The project's working rules are in `CLAUDE.md` at the repository root.

## The map of the code

| Path | Role |
|---|---|
| `firefly/auto_retrieval.py` | `firefly()`, the public entry point. Builds a `FitConfig` and a `FireflyRun` |
| `firefly/config.py` | `FitConfig`: every `firefly()` argument except the target, and the mission-dependent defaults. A unit test keeps it in step with the signature |
| `firefly/runner.py` | `FireflyRun`: picks the pipeline and zips the output however the run ends |
| `firefly/retrieval.py` | The `Retrieval` base (with the one `post_process` shell and its hooks) and `MultiRetrieval`, the one pipeline for every mission choice, TESS alone included. `run_retrieval` is called here |
| `firefly/curves.py` | `CurveSet`: split, normalise, sample and renumber filters; `capped_window` stops a window from reaching past 0.15 of the period |
| `firefly/results.py` | `FitResults`, `read_fitted_lc`, the summary tables |
| `firefly/prior_builder.py`, `firefly/ephemeris_source.py`, `firefly/analysis/ephemeris.py` | The priors, whose ephemeris they start from, and the ephemeris measured from the curves |
| `firefly/archive.py` | `ArchiveCatalog` (the shared `catalog`), download settings, target lists |
| `firefly/missions/` | `Mission` base, `TessMission`, `JwstMission`, `HstMission`, `KeplerMission`, `K2Mission`, `CheopsMission`, `ExternalMission`, `MISSIONS`; `hst_systematics.py` and `hst_reduction.py` beside HST |
| `firefly/analysis/verdict.py` | The verdict on a finished fit |
| `firefly/analysis/alignment.py` | The fold-alignment, batch-consistency and wrong-level checks |
| `firefly/utils/` | Small helpers that import nothing from Firefly: the data folder, words for a sentence, binning, a seeded stretch of `random` |
| `firefly/console/` (with `messages.py`, `styling.py`, `flicker.py`, `results_block.py`, `workers.py`) | How a run looks in a terminal, the colour roles, the firefly's flash, the result block, and quiet worker processes and the pools' guards ([ADR 0046](adr/0046-module-layout.md)) |
| `firefly/plotting/` | The density plot, the star and planet inset, the O-C plots |
| `validation/` | Evidence and tools, never imported by the package: the scoreboard, the dry-run and post-process comparisons, the console GIF |
| `examples/` | One script per mode and mission |
| `docs/adr/` | The design decision records |

For building on, the lower level pieces are these classes:

| Class | Module | Role |
|---|---|---|
| `FitConfig` | `firefly.config` | The settings of one run, with the same defaults as `firefly()` |
| `Mission`, `TessMission`, `JwstMission`, `HstMission`, `KeplerMission`, `K2Mission`, `CheopsMission`, `ExternalMission`, `MISSIONS` | `firefly.missions` | One telescope: finds, downloads and writes its light curves. `MISSIONS` maps the name used in `mission=` to its class |
| `PriorBuilder` | `firefly.prior_builder` | One planet's priors from an archive (`priors()` is a wrapper) |
| `ArchiveCatalog` | `firefly.archive` (shared as `firefly.archive.catalog`) | Downloads and loads the exoplanet archives |
| `MultiRetrieval` | `firefly.retrieval` | The one pipeline; TESS alone keeps its earlier settings and output where `as_before` says so |
| `FireflyRun` | `firefly.runner` | Chooses the pipeline and archives the run, also when it fails |

The detailed table is in `CLAUDE.md`. There is **one pipeline, not two**: TESS alone is the one-mission case of `MultiRetrieval`
([ADR 0029](adr/0029-one-pipeline.md)).

## Adding a telescope

Subclass `Mission` (`fetch`, and `from_config` and `density_cadence` if the defaults do not fit) and add it to `MISSIONS`.
`firefly/missions/jwst.py` is a full example. Set the class attributes (`timed`, `exposure`, `alone_as_before`, `ldtk_multiplier`) that give the
mission-dependent defaults; a mission that needs a reduction or a systematics model uses `Reduction` and `TableSystematics`
([ADR 0032](adr/0032-hst-as-a-mission.md)). Add a real-data test with a small fixture.

## Tests

```bash
python -I -m pytest tests -m 'not slow'     # about 1.5 minutes
python -I -m pytest tests                   # the full suite, about 10 minutes, before a merge
```

`pytest` and `pyte` are not project dependencies; install both into your environment. Without `pyte` the five terminal tests (slow) are
**skipped**, not run: read the "skipped" count before calling the full suite passed (nine slow tests in all). Run from anywhere except the repository root. The slow tests run
real TransitFit fits and a real retrieval in a pseudo-terminal. A test that runs a real pool should pass
`-o faulthandler_timeout=<seconds>`.

- `tests/test_units.py` and friends: the internals. `tests/test_interface.py`: keeps `FitConfig` and the driver scripts in step.
- `tests/test_real_data.py`: Firefly's code on real files, checked against the papers they come from (`tests/fixtures/README.md`
  says where each came from).
- **When adding a feature, add a real-data test with a small fixture and a README entry** (source, licence, what was done to it, the paper),
  and run a mutation check: break the code in a few places and confirm the tests fail.
- Neither the unit tests nor the real-data tests validate a real fit. That is done by running fits and reading the plots, and by the dated
  scoreboard ([ADR 0023](adr/0023-scoreboard-and-held-out-planets.md)).

A refactor that "changes nothing" must be shown to change nothing: `validation/scoreboard/dry_run.py` (priors, curves, detrending, the
call at `run_retrieval` bound with its defaults, the fitting mode and the console up to the fit) and `post_process_compare.py` (the console
of the Results stage and what a finished run leaves behind) against a frozen snapshot of the previous release, and the comparison must be shown able to fail.

## Starting a new feature

1. **Write an ADR** in `docs/adr/NNNN-short-name.md` from `docs/adr/template.md`: the feature, the decisions and why, the expected
   behaviour, and **the acceptance test, written before the runs that decide it**.
2. **Update the index** in `docs/adr/README.md`.
3. **Base the feature on real papers.** Look in [the literature index](literature.md) first; check each arXiv id against the arXiv API;
   say whether the relevant part was read; never quote values from memory; say plainly when a choice has no published support. Every paper
   you read goes into the index in the same session.
4. Report the criteria as met or not met **as written**, even when the result is better than the criteria. A criterion that was a poor
   yardstick is recorded as failed with the reason beside it, not rewritten.
5. **Update the documentation page** for anything a user sees, in the same pull request.

## Working conventions

- Use a branch, not `main`; stage named files, never `git add -A` or a directory; no `Co-Authored-By` or "generated with" lines.
- Bump the version with every change that is released, in one place (`__version__` in `firefly/__init__.py`): `fix:` raises the patch,
  `feat:` the minor (and a breaking change, while below 1.0); `docs:`, `test:`, `chore:` and `refactor:` with no change to behaviour leave
  it alone.
- Run fits from a scratch directory outside the repository; a long fit from a frozen snapshot so that editing the package does not change it.

## Building this documentation

```bash
pip install -r docs/requirements.txt
pip install .
python -m sphinx -b html -W --keep-going -n docs docs/_build/html
```

The same command runs in CI on every pull request that touches `docs/` or `firefly/`, and `main` is deployed to GitHub Pages
([ADR 0043](adr/0043-documentation-site.md)). `.readthedocs.yaml` also builds it on Read the Docs. The argument reference is generated from
the `firefly()` docstring, so a new argument needs its entry there.
