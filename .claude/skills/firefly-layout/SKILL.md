---
name: firefly-layout
description: Use when looking for where something is in the Firefly code, adding or moving a module, adding a telescope, or writing and running its tests. Holds the file-by-file table, how TESS alone differs, and what guards a change.
---

# Where things are, and the tests

Moved here from CLAUDE.md so that it loads only when the code is being worked on. Keep the table in step with the code.

## Layout

| Path | Role |
|---|---|
| `firefly/auto_retrieval.py` | `firefly()`, the public entry point. Builds a `FitConfig` and a `FireflyRun`. |
| `firefly/planet_queue.py` | `Queue` (ADR 0069): several planets, each in a process of its own that runs `firefly()`; `queue.json` says what was done, and a run tells the queue how it ended through the file named by `FIREFLY_OUTCOME` (`FireflyRun.tell`). One after another by default; with `share=True` they overlap: `utils/slots.py` holds the cores as `flock` locks, `share_the_sampler` makes TransitFit's `_run_dynesty` ask for one, and the queue opens a planet when a core stays free. `console/telling.py` hands each fit's status text to the queue, which pins a line for each. |
| `firefly/config.py` | `FitConfig`: every `firefly()` argument except the target, and the mission-dependent defaults. A unit test keeps it in step with the signature. |
| `firefly/runner.py` | `FireflyRun`: picks the pipeline and zips the output however the run ends. |
| `firefly/retrieval/` | `Retrieval`, the one pipeline for every mission choice (ADR 0029, 0078; `MultiRetrieval` before 0.67.0; TESS alone keeps its earlier settings and output where `self.as_before` says so). `__init__.py`: the run from start to end and the call to `run_retrieval`, which the harness replaces there. Its parts are mixins that share `self` and never import each other: `inputs.py` (curves, filters, detrending limits, fitting mode), `ephemeris.py` (P and t0), `checks.py` (what says something and changes nothing, and the verdict), `output.py` (results, plots, tables, `post_process` and the zip). **A new step goes into one of the four; a test keeps every file under 800 lines.** A test that patches a name patches it in the part that uses it (`retrieval.output.density_scatter`). |
| `firefly/curves.py` | `CurveSet`: split, normalise, sample and renumber filters; `capped_window` stops a transit window from reaching past 0.15 of the period (ADR 0037). |
| `firefly/results.py` | `FitResults`, `read_fitted_lc`, summary csv tables. |
| `firefly/prior/ephemeris_source.py` | Whose ephemeris the priors start from (ADR 0025): ExoClock's where it has the planet, NASA's otherwise, and the guard that lets NASA replace it when both disagree and the planet's own timings favour NASA. `firefly(ephemeris_source=...)`. The ExoClock download and cache are in `archive.py`. |
| `firefly/missions/hst.py` | `HstMission` (`mission='hst'`, ADR 0032): presplit only (a visit is never cut), `timed = False` (not timed for the data ephemeris), owns the `Wfc3Systematics` model, one filter in Iraclis' white-light band; the LDTk multiplier is 10 when `'hst'` is in the missions; `FitConfig.hst_visits` names visits; WFC3 is no longer an external-curves entry (`systematics` is refused). |
| `firefly/missions/hst_systematics.py` | Eq. 29 of the TransitFit paper as a picklable TransitFit custom detrending model, `Wfc3Systematics(TableSystematics)`, plus the orbit trimming (`trim_visit`, ADR 0011). |
| `firefly/missions/hst_reduction.py` | `IraclisReduction(Reduction)`, `reduce_visits` and `reduce_hst`: finds the WFC3/IR G141 transit visits on MAST (`select_visits`; `dedicated` keeps at most five orbits), downloads them, runs Iraclis in this process (a dependency since 0.24; Iraclis fetches its own calibration files) and caches the reductions in `firefly_runs/data/hst/<planet>/iraclis-<version>/`, outside the run folder (ADR 0012 revised 2026-12-13). |
| `firefly/missions/jwst_spectra.py` | A white-light curve summed from the stage 3 `x1dints` spectra where MAST's own is unusable (ADR 0061: NIRSpec NRS1, so all of G395M and the blue half of G395H): HTTP ranges, held in memory, only the csv written. `_SUMMED` in `jwst.py` lists the modes in which it was shown to be right; scored by `validation/jwst/spectra.py`. |
| `firefly/missions/kepler.py` | `KeplerMission` and `K2Mission` (ADR 0028): MAST light-curve files (PDCSAP flux, quality 0), BKJD times, long cadence smeared over its exposure; K2 is experimental (prints `K2_WARNING`). |
| `firefly/missions/cheops.py` | `CheopsMission` (ADR 0028): the public visits from DACE (`dace-query`), the default aperture, newest version of each visit, BJD in TT, the pipeline's event flags; no roll-angle terms (a known scattered-light bump in roll angle is left in). |
| `firefly/supersample.py` | The exposure smearing of long cadence data (Kipping's criterion for the number of sub-exposures, passed per filter to the TransitFit workers through an environment variable; ADR 0028). |
| `firefly/missions/systematics.py` | `TableSystematics`, the base of a mission's systematics model (ADR 0032): per-exposure facts recorded against the time while the mission reads the data and looked up again at fit time (TransitFit gives a custom model only the times and flux), a lookup that refuses an unrecorded time, pickling with the table. A subclass spells out its coefficients in `__call__` (TransitFit counts them from the signature). Only WFC3 uses it so far. |
| `firefly/missions/targets.py` | Which MAST targets are a planet's host (ADR 0056): within 10 arcsec of the star at the date (archive position at epoch 2015.5 plus proper motion), or within 60 with its name. JWST and HST use it; the name alone missed about half of the targets. |
| `firefly/missions/reduction.py` | `Reduction`, the base of a mission's reduction (ADR 0032): the cache outside the run folder keyed by the reducing software's version, the skip of what is reduced, the refusal before any download. A subclass says how to find, fetch and reduce a unit. Only Iraclis uses it so far. Files are flat in `missions/`: a mission is one file, and `<mission>_systematics.py` and `<mission>_reduction.py` sit beside it when it has them. |
| `firefly/analysis/ephemeris.py` | An ephemeris from the curves themselves (ADR 0015): a mid-time per curve with a fixed shape, a robust weighted linear fit, `shape_from_priors`. `Retrieval.centre_ephemeris` uses it for the P and t0 priors (`data_ephemeris=False` gives the archive's). `firefly/utils/binning.py` has the binning and beta shared with the density plot. `firefly/analysis/alignment.py` also has `folded_shifts` for `check_fold`. |
| `firefly/utils/` | Small helpers that import nothing from Firefly (ADR 0046 step 2; `tests/test_layout.py` checks it): `paths.py` (`DATA_DIR`), `text.py` (`plural`, `clock`, `ranges`), `binning.py`, `constants.py`, `rng.py` (`seeded_random`), `processes.py` (`default_processes`), `cache.py` (the downloads shared between run folders, ADR 0094; `tests/conftest.py` turns it off), `geometry.py` (`impact_parameter`, with the eccentricity), `jsonable.py` (`finite`: no NaN in a JSON file). |
| `firefly/console/` (`__init__.py` is the stateful part; `messages.py` the sentence builders with no state; `styling.py`, `flicker.py`, `results_block.py`, `workers.py`) | How a run looks in a terminal (ADR 0046): `stage()` rules, the `waiting()` firefly spinner (drawn only on a terminal, so logs do not change; `NO_COLOR` and `FIREFLY_PLAIN` turn it off) and `quiet_known_warnings()`, which leaves out three harmless third-party warnings, and `light_background()` (`FIREFLY_THEME` light or dark, else the `COLORFGBG` hint, else dark: macOS Terminal does not set it). |
| `firefly/console/flicker.py`, `console/styling.py`, `console/workers.py`, `console/results_block.py` | The firefly's flash model (private random stream, thread-safe); one colour role per kind of line and the stdout stand-in that applies it; quiet worker processes (a pool initializer sends each worker's output to `worker_logs/`, the parent counts batches from those files); the Results block, the fit beside the archive (ADR 0038). `console/sampling.py` (ADR 0048) holds the estimate of what is left of a batch, the bar that writes a worker's sampler state to `worker_logs/progress_<pid>.json` and the place in the fit; the parent reads the files once a second, and a log gets a line at least every 10 minutes. `PoolProxy.map` looks at the workers once a second and raises `WorkerDied` (naming the signal and `worker_logs/`) instead of waiting for ever for a killed worker (0.34.1). On a terminal `RoleProxy` breaks a long prose line between words. |
| `validation/` | Evidence and tools, never imported by the package. `scoreboard/`: `dry_run.py` (what a fit would be given), `post_process_compare.py` (what a run leaves behind), `compare.py` and `score.py` (the scoreboard of ADR 0023), `norm_arms.py` (reads the ADR 0040 arms), `ecc_offline.py` (ADR 0039), `window_*.py` (ADR 0037); `console_gif/` (how the README gif was made); each result file is dated. |
| `examples/` | One script per mode and mission (TESS, TTV, JWST, joint, ground, HST, every kind at once), each with its own work directory outside the repo (`_setup.py`); `tests/test_examples.py` checks them without a fit. |
| `firefly/analysis/fast_fit.py` | The fast fit of the folded curve (ADR 0045): `prior_start='fit'`, an option, off by default; also used by `validation/fastfit/` and `validation/marginal/`. Its limb darkening is fitted, not fixed: generic values held fixed moved WASP-18 b by 1.8 prior widths. |
| `firefly/analysis/period_change.py` | `period_change(epochs, times, errors)`: a changing period against a constant one (ADR 0053), graded on the BIC with scaled errors and any one time left out. A run writes `mid_times.csv` and speaks only of a change. |
| `firefly/analysis/posterior.py` | What a run reports (ADR 0065): the weighted median and the 16th and 84th percentiles of Rp/R\*, a/R\*, i and b, from the pickles TransitFit leaves in `quicksaves/`, read before they are deleted; `posterior.csv`. TransitFit's own `median` is unweighted. |
| `firefly/analysis/verdict.py` | The verdict on a finished fit (ADR 0049): `gather` reads numbers from the run folder, `judge` turns them into `no valid solution`, `questionable solution` or `no inconsistency found` (before 0.50 `do not use`, `caution`, `no problem found`) with reasons, and holds every threshold. Never call the top grade "trust": 11 of 29 fits far from the published values get it. Scored with `validation/verdict/`. |
| `firefly/analysis/repair.py` | `remedy`: whether a failed fit is made once more and with what (ADR 0057; `FireflyRun.fit_again` does it). Only remedies with evidence: so far `level_bound` for a TESS fit that lost a transit that is in the data. |
| `firefly/analysis/duration.py`, `analysis/stars.py`, `analysis/orbit_check.py` | Checks which change nothing (ADR 0071): the transit's duration from the lightcurves alone, a/R\* from the star by Kepler's third law (`utils/star.py`), and the archive's eccentric orbit against radial velocities. |
| `firefly/analysis/jumps.py`, `analysis/outliers.py` | Sudden jumps in the residuals, as from a JWST mirror segment (ADR 0077), and points far from their neighbours (ADR 0080). A mission asks for each with `jumps` and `outliers`. |
| `firefly/analysis/find.py` | The transit looked for in the uncut light curves, all epochs stacked, when the ephemeris's error at the data is over a quarter of the duration (ADR 0060; TESS alone, before the cut). |
| `firefly/analysis/preflight.py` | Before the fit (ADR 0054): the depth of the transit at the predicted times with the archive's shape and its S/N, per filter; two warnings (under 7.1; a depth the Rp/R\* prior cannot reach) and `preflight.json`, which the verdict reads. Advisory: it changes nothing. Biased low for b above 0.6. |
| `firefly/analysis/atmosphere.py` | After a fit of two filters or more (ADR 0079): a filter whose Rp/R\* is over 6 scale heights, 3 errors and 3% from the best measured one is named, and `late_by` says how far an uneven atmosphere moves the mid-time. **On trial**: do not change the limit; `validation/atmosphere/monitor.py` counts what it names, and the ADR says when it is kept or taken out. It does not find a wrong geometry. |
| `firefly/analysis/alignment.py` | After a folded fit: `fold_alignment` compares each filter's own fit with the ephemeris it was folded with, `misaligned` words the warnings (ADR 0010); and, for every fit, `curve_levels` and `wrong_level`, which warn about curves whose median is more than 5% from 1 (ADR 0034). |
| `firefly/missions/` | `Mission` base, `TessMission`, `JwstMission`, `ExternalMission`, `FilterSet`, and the `MISSIONS` registry. The mission-dependent defaults are attributes of the missions (ADR 0029 step 4): `alone_as_before` (TESS: its earlier settings hold when it is the only mission: raw flux, +-1000 detrending limits, no jitter term, no LDTk multiplier), `ldtk_multiplier` (10 for JWST and HST, the largest of the fitted missions wins), `timed` and `exposure`; `FitConfig.as_before` reads them. |
| `firefly/radial/` | `velocities('<planet>')` (ADR 0067): the public radial velocities fitted by themselves: K, e, w, gravity, mass. `sources.py` (HARPS RVBank, HIRES, NASA's files; cleaning, one set for each instrument), `orbit.py` (the fit, a process of its own that imports nothing from Firefly), `velocities.py` (the function and the rule for a real eccentricity). No transit fit uses any of it; its errors on `e` can be too small (WASP-14 b). Scored by `validation/velocities/score.py`. |
| `firefly/prior/archive.py` | `ArchiveCatalog` (shared instance `catalog`), download settings, target lists. |
| `firefly/prior/builder.py` | `PriorBuilder` and `priors()`. (The folder is `prior`, since `firefly.priors` is the function; ADR 0078.) |
| `firefly/plotting/` | `density.py` (with the t1/t4 lines and the star and planet inset, ADR 0036), `system.py` (what the inset shows and where each number comes from: fit, archive or illustrative), `orbit.py` (the orbit as Earth sees it, for the inset), `textures.py` (the procedural pictures of the star, planet and Earth), `timing.py` (O-C), `style.py`. |
| `firefly/plotting/combined.py` | Every filter of a fit in one plot, by point density and by mission (ADR 0076). |
| `firefly/utils/retry.py` | `asked`: ask an archive again when it does not answer. |
| `firefly/discovery.py` | `mast`. |
| `firefly/transitfit/` | A copy of the TransitFit fork, made by `validation/packaging/bundle_transitfit.py` (ADR 0083). **Never edited by hand**: change the fork and copy it again. Import `firefly.transitfit`, never `transitfit`. |
| `docs/adr/` | Architecture decision records and their index. |
| `docs/conf.py`, `docs/index.md`, `docs/guide/`, `docs/reference/`, `docs/_static/` | The documentation site (ADR 0043): Sphinx, `myst_parser`, the Read the Docs theme with a firefly colour scheme; the pages of the user guide and reference, with the ADRs and notes rendered where they are. Built by `.github/workflows/docs.yml` (`-W`, so a warning fails the pull request) and deployed to GitHub Pages; `.readthedocs.yaml` builds the same sources. `tests/test_docs.py` keeps the argument, mission, environment-variable and warning references in step with the code. |
| `docs/jwst-fitting-research.md` | Literature check, verdict per choice, limitations (its next steps live in the roadmap). |
| `docs/hst-support-notes.md` | What was learned about HST data on MAST, the Iraclis spike and what the TransitFit authors did (HST is now `mission='hst'`, ADR 0032). |
| `docs/literature.md` | **The index of every paper read**: arXiv ID (API-checked), what was read and how, what it gave, where it is recorded. Add to it whenever you read a paper. |
| `docs/priors-in-the-literature.md` | How fifteen published transit fits choose their priors, each entry tagged with where it was read; the evidence for the stage 2 rule ADRs. |
| `docs/roadmap.md` | The one roadmap (rewritten 2026-12-15): the goal, where we are, the stages and their state, what is next, and the open items carried over from the earlier plans. `docs/review-2026-12-07.md` is the evidence audit of ADRs 0001 to 0015 that the 2026-12-07 plan followed. |
| `docs/transitfit-4-review.md` | What TransitFit 4.3.0 adds over 3.4.1 and which of it Firefly could use. |
| `docs/literature-notes-2026-12-13.md`, `docs/reference-values.csv`, `docs/wasp43b-report.md`, `docs/legacy-differences.md` | What the TransitFit paper's case studies did (read 2026-12-13), the register of published values the tests and scoreboard use, the WASP-43 b check against the SPEARNET paper, and what differs from the pre-rewrite code. |
| `docs/images/` | Example density plots used in the README. |

To add a telescope: subclass `Mission` (`fetch`, and `from_config` /
`density_cadence` if the defaults do not fit) and add it to `MISSIONS`.

`mission='tess'` (the default) goes through `Retrieval` like every mission choice (ADR 0029 step 5; `TessRetrieval` was deleted).
Where TESS alone keeps the settings and the output of the earlier TESS-only pipeline (raw flux and +-1000 limits, the priors file the user may
edit, a quick plot of every split curve, the sensitivity numbers, the `spear.csv` row, the zip under `firefly_runs/<fitting mode>/`, the TTV fit) the
class asks `self.as_before`, which the missions answer (`Mission.alone_as_before`). **Parity with the old TESS-only pipeline is not a
constraint (owner, 2026-12-11): TESS behaviour may change where that is an improvement.** Such a change needs its ADR and evidence that it is better (the scoreboard of ADR 0023, real-data tests), and a
version bump. The record of what already differs from the old code is `docs/legacy-differences.md`. Differences nobody intended are still bugs.
One pipeline is built (ADR 0029). What remains are the `as_before` branches, each of which goes by an edit of an attribute or of one branch, once evidence decides TESS's default.

## Tests

There is no parity test (removed 2026-12-13: it compared against the archived pre-rewrite code and
would have held back the TESS pipeline). What guards a change is: `tests/test_units.py` for the internals,
`tests/test_interface.py` to keep `FitConfig` and the driver scripts in step, the real-data tests below,
and the dated scoreboard of ADR 0023 for fits (`validation/scoreboard/`, with `dry_run.py` to find which
planets a change touches).

`tests/test_archive.py` covers the archive helpers (name/link pairing, every archive
fetched once, `_tic()` working standalone) with no network.
`tests/test_transitfit_compat.py` checks Firefly's calls against the installed
TransitFit signatures and runs a small synthetic retrieval to check the output files
and columns Firefly reads. Run `python -I -m pytest <repo>/tests` from anywhere. The slow tests carry the `slow` marker (two real TransitFit fits in `tests/test_hst.py`, two in `tests/test_transitfit_compat.py`, three in `tests/test_queue_sharing.py` and four in `tests/test_console_acceptance.py`: a real retrieval in a pseudo-terminal fed to pyte, under spawn and fork, once as it should run and once with a worker killed): `-m 'not slow'` is the quick run (about 4 minutes, 1,426 tests at 0.73.0) and the 13 slow tests (about 15 minutes) run from a frozen snapshot before a change to the code is merged. pytest
and pyte are not project dependencies; install both into the venv (without pyte the five terminal tests are skipped, which happened unnoticed in the
full run before PR #143: read the skipped count). Neither validates a real fit:
that is done by running fits and reading the plots (see "Running and checking a fit" in the `firefly-verify-fit` skill).

`tests/test_real_data.py` runs Firefly's code on real files and checks the fixtures
against the papers they come from; `tests/fixtures/README.md` says where each fixture
came from, which are independent data (a journal table, MAST white-light products) and which
are earlier Firefly or TransitFit output (regression checks only). `tests/test_external.py`
covers external curves, `tests/test_fitting_mode.py` the mode choice and the fold-alignment
check, `tests/test_hst_reduction.py` the visit selection (and the five-orbit rule), the cache and the in-process Iraclis call against a stand-in module (no Iraclis needed), `tests/test_reduction_base.py` and `tests/test_systematics_base.py` the shared bases, `tests/test_hst.py` the WFC3 model and `HstMission` (two of its tests run real TransitFit fits
with `nprocs=2`, about 4 minutes in all), `tests/test_one_pipeline.py` the shared steps of ADR 0029, `tests/test_ttv_summary.py` the O-C summary on a synthetic timing series, and `tests/test_workers.py` and `tests/test_console_colour.py` the quiet workers and the colour of the console. A test that runs a real pool must pass `-o faulthandler_timeout=<seconds>`: a pool that loses a task used to wait for ever. **When adding a feature, add a real-data test with a small fixture and a README
entry** (source, licence, what was done to it, the paper it is tied to), and run a
mutation check: break the code in a few places and confirm the tests fail.

## Scripts, drivers and workers

- TransitFit makes pools (`mp.Pool`, also through `get_context`) and `ProcessPoolExecutor`s, nested for filters and batches (ADR 0092). `console/workers.hook` replaces both, in the parent and in every worker; a new way of starting processes in the fork needs the same.
- **A user's script needs no `if __name__ == '__main__':` guard and no BLAS variables for `nprocs > 1` since 0.35 (ADR 0044): Firefly's
  pools leave out the import of the main script and set the variables for the workers.** Keep the guard in every driver and test
  of this repository all the same (a test that makes a pool of its own is not covered, and a custom detrending model defined in the
  script keeps the import), and workers import whatever `firefly` is on `sys.path`: put the code folder there by absolute path.
