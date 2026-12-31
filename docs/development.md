# Development

This page is intended for anyone who wishes to change or extend Firefly. It describes how the code is organised, how to add a telescope, and how changes are
tested. For how to report a problem or propose a change, see the
[contributing guide](https://github.com/sourestdeeds/firefly/blob/main/CONTRIBUTING.md). The working rules are found in `CLAUDE.md` and the skills in `.claude/skills/`, from the root of
the repository.

## Structure of the code

| Path | Role |
|---|---|
| `firefly/auto_retrieval.py` | `firefly()`, the public entry point. Builds a `FitConfig` and a `FireflyRun` |
| `firefly/config.py` | `FitConfig`: every argument of `firefly()` except the target, along with the defaults which depend on the mission |
| `firefly/runner.py` | `FireflyRun`: picks the pipeline and zips the output however the run ends |
| `firefly/retrieval/` | `Retrieval`, the pipeline used for every mission. `__init__.py` contains the run from start to finish, and calls TransitFit. The rest is divided between `inputs.py` (the lightcurves and settings), `ephemeris.py` (the period and mid-time), `checks.py` (the checks and the verdict) and `output.py` (the plots, tables and zip file) ([ADR 0078](adr/0078-split-the-retrieval.md)) |
| `firefly/planet_queue.py` | `Queue`, which fits a list of planets |
| `firefly/curves.py` | `CurveSet`, which splits, normalises and samples the lightcurves, and `capped_window`, which limits the data kept around each transit |
| `firefly/results.py` | `FitResults`, `read_fitted_lc`, the summary tables |
| `firefly/prior/builder.py`, `firefly/prior/ephemeris_source.py`, `firefly/analysis/ephemeris.py` | The priors, the choice of ephemeris, and the ephemeris measured from the lightcurves |
| `firefly/prior/archive.py` | `ArchiveCatalog` (the shared `catalog`), download settings, target lists |
| `firefly/missions/` | `Mission` base, `TessMission`, `JwstMission`, `HstMission`, `KeplerMission`, `K2Mission`, `CheopsMission`, `ExternalMission`, `MISSIONS`; `hst_systematics.py` and `hst_reduction.py` beside HST |
| `firefly/analysis/verdict.py` | The verdict on a finished fit |
| `firefly/analysis/alignment.py` | The fold-alignment, batch-consistency and wrong-level checks |
| `firefly/utils/` | Small functions which do not depend on the rest of Firefly |
| `firefly/console/` (with `messages.py`, `styling.py`, `flicker.py`, `results_block.py`, `workers.py`) | The appearance of the console, the results table, and the handling of the processes ([ADR 0046](adr/0046-module-layout.md)) |
| `firefly/plotting/` | The density plot, the star and planet inset, the O-C plots |
| `validation/` | The tests made against published values, and the tools used for them. This is never imported by the package |
| `examples/` | A script for each mission |
| `docs/adr/` | The design decisions |

When building on Firefly, the most useful classes are as follows:

| Class | Module | Role |
|---|---|---|
| `FitConfig` | `firefly.config` | The settings of one run, with the same defaults as `firefly()` |
| `Mission`, `TessMission`, `JwstMission`, `HstMission`, `KeplerMission`, `K2Mission`, `CheopsMission`, `ExternalMission`, `MISSIONS` | `firefly.missions` | A telescope, which finds, downloads and saves its lightcurves. `MISSIONS` gives the class for each name used in `mission` |
| `PriorBuilder` | `firefly.prior.builder` (`firefly.prior_builder` before version 0.68.0) | The priors for a planet, as used by `priors()` |
| `ArchiveCatalog` | `firefly.prior.archive` (shared as `firefly.prior.archive.catalog`; `firefly.archive` before version 0.68.0) | Downloads and loads the exoplanet archives |
| `Retrieval` (`MultiRetrieval` before version 0.67.0) | `firefly.retrieval` | The pipeline. `as_before` marks where TESS alone keeps different settings |
| `FireflyRun` | `firefly.runner` | Runs the pipeline and saves the result, including when it fails |

The same pipeline is used for every mission, with TESS on its own being the simplest case ([ADR 0029](adr/0029-one-pipeline.md)).

## Adding a telescope

A new telescope requires only a single class:

1. Create a subclass of `Mission` with a `fetch` method, which downloads the data and saves each lightcurve. `firefly/missions/jwst.py` is a complete example.
2. Set the attributes which control the defaults, as listed in [the missions](reference/missions.md#attributes-of-a-mission).
3. If necessary, override `from_config` and `density_cadence`.
4. Add the class to `MISSIONS`.
5. Add a test using a small amount of real data.

If the data must first be reduced, or requires its own model for the systematics, make use of `Reduction` and `TableSystematics`
([ADR 0032](adr/0032-hst-as-a-mission.md)).

## Tests

```bash
python -I -m pytest tests -m 'not slow'     # around 4 minutes
python -I -m pytest tests                   # all tests, around 15 minutes
```

The tests require `pytest` and `pyte`, which are not installed with Firefly. Without `pyte`, the tests of the console are skipped, so check the number skipped
before relying on the result. They should be run from outside the root of the repository. The slow tests include real fits, and should be run before a change is
merged.

- `tests/test_units.py`, and others like it, test individual parts of the code.
- `tests/test_interface.py` checks that the arguments and scripts agree with each other.
- `tests/test_real_data.py` uses real data, and compares it with the papers it was taken from. The source of each file is given in `tests/fixtures/README.md`.

Each new feature should include a test with real data. To confirm that a test is effective, break the code deliberately and check that the test fails.

These tests do not show that a fit is scientifically correct. For this, real fits are compared with published values, as described in
[ADR 0023](adr/0023-scoreboard-and-held-out-planets.md).

If a change is not intended to alter any results, this should be demonstrated. `validation/scoreboard/dry_run.py` compares everything given to TransitFit with the
previous version, and `post_process_compare.py` compares the output. Tests which use several processes should be run with
`-o faulthandler_timeout=<seconds>`, so that they cannot wait indefinitely.

## Adding a feature

1. Write a design decision (ADR) in `docs/adr/`, using `docs/adr/template.md`. This includes the criteria for success, which must be written before the tests are run.
2. Add it to the index in `docs/adr/README.md`.
3. Base the feature on published work. Begin with [the literature index](literature.md), and add any new papers to it. Values should be read directly from a paper, and
   if there is no published support for a choice, this should be stated.
4. Report whether each criterion was met exactly as it was written.
5. Update the documentation for anything which affects the user, and add a line to `CHANGELOG.md`.

## Contributing changes

- Work on a branch rather than `main`, and add files to a commit by name.
- Increase the version for every change to the code, in `firefly/__init__.py`. A fix increases the last number, and a new feature the middle number. Changes to only the
  documentation or tests do not need a new version.
- Run fits from a directory outside of the repository. For long fits, use a separate copy of the code, so that it is not affected by further changes.

## Building the documentation

```bash
pip install -r docs/requirements.txt
pip install .
python -m sphinx -b html -W --keep-going -n docs docs/_build/html
```

The documentation is built automatically for each pull request, and published once it is merged ([ADR 0043](adr/0043-documentation-site.md)). The reference for each
function is generated from its docstring, so a new argument should be described there.
