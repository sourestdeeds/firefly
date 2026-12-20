# 0029: One pipeline: TessRetrieval folded into MultiRetrieval

- Status: **Proposed** (2026-12-13; the owner: "we should eventually integrate the tess pipeline so it's not standalone and duplicated code"). A plan only; no code, no fit
- Date: 2026-12-13

## Feature
Firefly has two pipelines in `firefly/retrieval.py` (996 lines): `TessRetrieval` (TESS only, kept to behave as the pre-rewrite code did) and
`MultiRetrieval` (anything with JWST, HST, external curves, and now Kepler, K2 and CHEOPS). They share a base class, but each has its own
`run`, `prepare_curves`, `adapt_priors`, `post_process`, `transitfit_options` and `detrending_models`, and `FitConfig.resolve` forks on
`tess_only`. The parity tests that tied the TESS path to the old code were removed on 2026-12-13, so nothing now needs the two to stay apart. The
end state: **one pipeline that takes a list of missions, where TESS only is the one-mission case**, with the TESS-only features (TTV fits, editing the
priors file) kept as options of it, not as a second code path. Two code paths mean every improvement (the data ephemeris, ADR 0020's eccentricity
rule, error scaling, the exposure smearing of ADR 0028) is written twice or reaches TESS late; the TESS path has already fallen behind on those.

## Scientific basis
This is a restructuring, so it has none of its own: **no published support is claimed for it.** The behaviours that differ between the two
pipelines are science choices and each needs its own evidence (below); the TransitFit paper (Hayes et al., arXiv:2103.12139) is the reference for
what the options mean, as in the ADRs that introduced them. Read for this ADR: the two classes in the source of `firefly/retrieval.py` at `origin/main`
(0.22.1) and `firefly/config.py`; no paper.

## Where the two pipelines differ (read from the code, 2026-12-13)
| | `TessRetrieval` | `MultiRetrieval` | To decide |
|---|---|---|---|
| curves | `TessMission.download()` then `CurveSet.split`, `curve_sample` | `Mission.fetch()` of each mission, one filter each, `sample_each_filter` | none: the same data; use `fetch` |
| priors file | `check_priors` can wait for the user to edit it (`auto=False`, or a missing value); `adapt_priors` skips then | `adapt_priors(curves, n_filters)`, no waiting | keep the editing as an option of the one pipeline |
| detrending limits | +-1000 (flux in e-/s, un-normalised) | +-1 (each curve divided by its median) | `TessRetrieval` cuts with `normalised=False` (the epochs stay in e-/s and TransitFit's `normalise` option divides them), `MultiRetrieval` with `normalised=True`: so the two write **different curve files**, and the limits follow (CLAUDE.md, "Detrending limits": the wide ones let the polynomial run away on flux near 1). Step 1 therefore keeps `normalised=False` for a TESS-only run, or the dry run's curve hash changes |
| `error_scaling` (a jitter per curve) | none | on, limits [1e-7, 1e-2] | roadmap 2.5: needs scoreboard evidence |
| `ldtk_uncertainty_multiplier` | ignored with a printed note | 10 with JWST or HST, else 1 | with TESS it is 1 in both, so no change |
| eccentricity | the archive's e and omega, as the old code did | fixed circular unless detected (ADR 0020) | the roadmap's "same rule on TESS, once scored" |
| TTV mode | `fit_ttv`: SPEARNET archive, fixed P, O-C plots, `spear_ttv.csv` | `ValueError` | keep as an option; the O-C step is TESS-shaped |
| fitting mode | the config's | `choose_fitting_mode` (ADR 0010) switches to `all` when no filter has 3 curves | for one filter with 3 or more curves the two agree; fewer than 3 curves differ |
| data ephemeris | yes (ADR 0015) | yes | none |
| results | `post_process`: density plot with the TESS cadence and sensitivity numbers, `spear.csv` row, zip under `firefly/<fitting_mode>/` | per-filter density plots through each mission, no sensitivity, zip under `firefly/` | the output layout is a user-facing change; list it and bump the version |
| plots | `quick_plots` of every split curve | none | keep as an option |

## Acceptance test (written before the work)
Step by step, because most of the table is a behaviour change:
1. **A pure move must change nothing.** A step that only shares code (curves through `fetch`, one `post_process` shell) must give TESS-only runs the same
   priors table and the same cut curves as before, **shown by the dry run** (`validation/scoreboard/dry_run.py --compare` on the 14 scoreboard planets: 0
   planets differ), plus the existing tests. The dry run does not see the sampler or the fit, so a step that touches those is not a pure move.
2. **A behaviour change is a separate ADR and a version bump**, scored on the scoreboard (ADR 0023): no planet worse by more than its scatter and one combined
   sigma, and the reason to change shown (a narrower posterior, a better agreement with the published values). Error scaling, the eccentricity rule and the
   detrending limits are three such changes.
3. **Wrong** if a TESS-only user's command, its console output, its output files or its zip layout change without the PR saying so.

## Decisions (proposed; none taken)
- **Order of the steps, smallest first, each its own PR:**
  1. `MultiRetrieval` and `TessRetrieval` take their curves through the same `Mission.fetch` and `CurveSet` code (the duplicated `prepare_curves`).
  2. One `adapt_priors` and one place that decides the priors file may be edited.
  3. One `post_process` shell with the TTV and the sensitivity numbers as steps it can include.
  4. `FitConfig.resolve` stops forking on `tess_only`: the mission-dependent defaults become properties of the missions, as `Mission.exposure` already is.
  5. `TessRetrieval` is deleted and `mission='tess'` goes through `MultiRetrieval`.
  The behaviour changes of the table (error scaling, detrending limits, the eccentricity rule, the output layout) are **not** part of this sequence: each is
  decided on its evidence, before or after step 5; until then the one pipeline keeps the TESS value for a TESS-only run.
- **Rejected:** a rewrite in one go (nothing would show which change moved a result); keeping `TessRetrieval` as a thin subclass with its own defaults forever (the duplication returns).

## Progress
- **Step 1 done (2026-12-13, draft PR, stacked on #49):** `Retrieval.cut_curves` is the one place curve files are cut into epochs; the TESS-only path now takes
  its curves through `TessMission.fetch` like every mission, and keeps `normalised=False` (see the table). Dry run of the 14 scoreboard planets against the 0.22.1
  snapshot: **0 of 14 differ** (priors, cut-curve hashes and fitting mode). Tests: `tests/test_one_pipeline.py` (4; four deliberate breaks caught) and the full suite
  (381 passed, the two heavy HST fits excluded). The dry run does not see the sampler or the console, and the console of a TESS-only run was not compared line by line.

- **Step 2 done (2026-12-13, stacked on step 1):** one `Retrieval.adapt_priors(curves, n_filters=1)`; `priors_locked()` is the only thing the two pipelines still differ on
  (TESS-only: TTV fit, `auto=False` or priors the user was asked to edit; multi-mission: never). Dry run: **0 of 14 differ**. 4 new tests (six deliberate breaks, five caught
  by the tests; the sixth was a docstring). **Found while doing it:** CLAUDE.md says `auto=False` keeps the user's edited priors for both pipelines, but `MultiRetrieval`
  never waits for an edit and never skipped the adaptation, so for a multi-mission run `auto=False` has no effect. Not changed here (it is a behaviour change: whether the
  one pipeline waits for the user to edit the priors is still to be decided).

- **A harness for steps 3 to 5 (2026-12-19).** The dry run stops at TransitFit and cannot see the end of a run, the console or the options TransitFit is given, so it was extended and a second tool added, both in `validation/scoreboard/`: `dry_run.py` now also records `transitfit_options()` (what `run_retrieval` is given besides the files), the fitting mode the retrieval reports, and the console up to the fit (folders and times made constant), and `--compare` prints a diff of the console; `post_process_compare.py` takes a finished run's zip, puts it back as the planet's folder, runs the code's end-of-run on it and compares the file tree of what is left (text files by hash, images by size, the zip's members one by one), the archive name, and the row added to `spear.csv` without its date. Baseline: a snapshot of `main` at 0.34.2 (`e30d0f5`). Two runs of the baseline agree with each other (750 files, identical), so the tool does not make noise.
- **Step 3 done (2026-12-19, `refactor:`, no version bump): one `Retrieval.post_process(labels, owners, transits)` shell** with hooks (`make_plots`, `archive_name`, `clear_quicksaves`, `summarise`, `remove_run_folder`), which `TessRetrieval` and `MultiRetrieval` fill with what each did before: the sensitivity numbers, the `spear.csv` row, the TTV O-C step and the zip under `firefly/<mode>/` or `firefly/ttv/<mode>/` stay with the TESS-only hooks, the filter labels, per-filter density plots and `firefly/<name>.zip` with the multi-mission ones, and the run folder is removed always for a TESS-only run and only when `clean` for the other. Evidence: the dry run of the 14 scoreboard planets, 0 of 14 differ (priors, curves, detrending, the options given to TransitFit, the fitting mode, the console to the fit); the end of a real TESS-only run (WASP-4 b, 0.34.0) and of a real joint TESS+JWST run (WASP-39 b) give identical trees, archive names and `spear.csv` rows from the old and the new code; 4 tests, 4 mutations caught. **Not covered: the TTV summary** (`summarise_ttv`, no finished TTV run exists to replay) is moved unchanged, not exercised.
- **Step 4 done (2026-12-19, `refactor:`, no version bump): the defaults that depend on the missions are read off the missions.** `Mission.alone_as_before` (True for TESS: when it is the only mission the earlier pipeline's settings hold) and `Mission.ldtk_multiplier` (10 for JWST and HST, else 1; the largest of the fitted missions is used) replace the names `'jwst'`, `'hst'` and `tess_only` in `FitConfig.resolve` (new property `FitConfig.as_before`). `tess_only` stays for the choice of class, `runner.py`'s message and `warn_if_period_can_drift`, until step 5. Evidence: the same harness against the 0.34.2 baseline, now also with the console up to the fit (fixed: the first baseline had its log cut before the Fitting stage, because the child read it unflushed; the comparison was shown to fail on an added console line and a changed option), **and with `fit_ttv=True` and `auto=False` on three planets each: 0 of 14, 0 of 3 and 0 of 3 differ**. Resolve gives the same limits, multiplier and error scaling as the old name rules for ten combinations of missions (tests, three mutations caught).
- **Step 5 deferred on purpose (2026-12-19).** Merging the two classes now would leave one class with about eight "legacy TESS" branches: the filter file (`FILTER_PATH` against a per-run `filters.csv`; the same content), waiting for the user to edit the priors (`check_priors`), `normalised=False` curves with +-1000 limits, no jitter term, `quick_plots`, the fitting mode taken from the config rather than chosen, the zip name from `hlsp` and its folder, and TTV. Most of those are behaviours that ADR 0030, ADR 0040 and the jitter question (roadmap item 4) are deciding on evidence; once they are decided the TESS-only path differs from the multi-mission path in very little and the fold is a deletion, not a merge with flags. Before step 5 the harness needs two additions: capture the call at `run_retrieval` (bound arguments with their defaults, so "same call" is told from "different call" once `transitfit_options` grows from `{allow_ttv}` to the full dict) and compare the end-of-run console. `summarise_ttv` is now covered by a synthetic test (`tests/test_ttv_summary.py`); a finished TTV run to replay would still be better.

- **Step 5 assessed again (2026-12-20): what still stands between the code and the deletion.** Reading the differences of the table above against what has been decided since:

  | Difference | State | Blocks the fold? |
  |---|---|---|
  | The filter file (`FILTER_PATH` against a per-run `filters.csv`) | the same content | **No**: mechanical |
  | Waiting for the user to edit the priors (`check_priors`, `auto=False`, a missing value) | an option of the one pipeline | **No**: mechanical (`priors_locked()` already isolates it) |
  | Raw flux, +-1000 limits, no jitter term, no LDTk multiplier when TESS is alone | **already a data attribute of the mission** (`Mission.alone_as_before`, step 4), not a branch | **No**. What is *undecided* is whether the defaults should change: ADR 0030 (arm B on its own was never run; B5, arm B with the bound, did not reproduce D5, so TESS stays on raw flux and +-1000 for now), ADR 0040 (the bound is not adopted) and the jitter question (roadmap item 4; the 55 Cnc e jitter arm of the B5 queue has finished and is unread). A later decision changes the attribute, not the class |
  | The eccentricity rule | **decided** (ADR 0039: circular for TESS alone unless asked) and in code for both pipelines | No |
  | `quick_plots` of every split curve | an option | **No**: mechanical |
  | Fitting mode from the config against `choose_fitting_mode` | the two agree for one filter with three or more curves, and for one filter with fewer TransitFit falls back itself | **No**: to be shown by the dry run |
  | Zip name and folder (`firefly/<fitting_mode>/`), the row of `spear.csv`, the sensitivity numbers of the density plot | **already behind the hooks of step 3** (`archive_name`, `summarise`, `make_plots`) | **No**; the output layout is user-facing, so it stays as it is |
  | TTV mode (`fit_ttv`: the SPEARNET archive, fixed P, O-C plots, `spear_ttv.csv`) | behind `summarise`; refused for several missions | **No**: becomes a check of the mission list |
  | The harness: the call at `run_retrieval` and the end-of-run console are not compared | **two additions to `validation/scoreboard/` are missing** | **Yes, the only thing**: without them "same call" cannot be told from "different call" once `transitfit_options` is the full dict |

  So the fold is now a deletion of about 200 lines plus those two harness additions; **no scientific decision is needed first**, provided the TESS-alone defaults stay as `alone_as_before` states them, and the decisions that remain (jitter, normalisation, the bound) become later edits of that attribute with their own evidence. Estimated at one working session with the harness work. Not started: it is to follow ADR 0046 step 1 (the `console/` package), which touches the same file's imports only.

- **Step 5 acceptance test (written 2026-12-20, before any code or run of it).** `TessRetrieval` is deleted and `mission='tess'` goes through `MultiRetrieval`. The baseline is the frozen 0.35.0 snapshot (`~/DEV/firefly-snap-035`). Allowed differences are listed here, so that none is blessed after the runs; anything else counts as a failure.
  1. **Harness first, shown able to fail.** `dry_run.py` captures the call at `run_retrieval` itself (the module global `fit` calls is replaced by a stub that binds the arguments with `inspect.signature(...).bind(...).apply_defaults()`, records them and stops), so the options TransitFit would be given are compared as bound arguments, defaults included. `post_process_compare.py` runs the Results stage (`check_fold` where it exists, `check_inclination`, `check_curve_levels`, `show_results`) and then `post_process`, and compares that console as well as the tree. Both are run on the 0.35.0 snapshot and on current `main` (same code apart from the console package, already shown to change nothing) and must give **0 differences**; then one option and one console line are broken and the comparison must catch both.
  2. **Dry run**, 0.35.0 snapshot against the fold: `{}`, `nprocs=8`, `fit_ttv=True`, `auto=False` and `curve_sample=0.5`, on WASP-43 b, WASP-4 b and TrES-2 b (the fifth setting is there because `curves.sample` and `sample_each_filter` may draw differently from one seed, which the default of 1 never shows). **Required: 0 planets differ** in priors, cut curves, detrending, the filter file's content, the bound call at `run_retrieval`, the fitting mode and the console to the fit, with these exceptions only: the path of the filter file argument (its content is compared), and `fitting_mode.json` existing (the harness reads the mode from `fitting_mode_used` for both). A multi-mission dry run (TESS + JWST of WASP-39 b) is also required to show 0 differences, since `MultiRetrieval` is the class that stays.
  3. **End of run**, the tail replayed on the finished WASP-4 b TESS-only run, the joint WASP-39 b run and the JWST-only run: console and tree **identical**.
  4. **Allowed output differences in a real TESS-only run's zip**, to be named in the pull request: `filters.csv`, `filter_labels.csv` and `fitting_mode.json` in the run folder (the multi-mission path writes them, the TESS-only path did not), and `TESS_filter_path.csv` is no longer the file TransitFit reads. Nothing else in the tree or the zip may change, and no console line.
  5. **One real TESS-only fit of a cheap planet** (WASP-4 b, reduced `curve_sample` and `nlive`, one process) from the snapshot and from the fold, same seed. Before comparing, two runs of the snapshot are compared with each other: if they agree to the last digit, the fold must too; if not, the yardstick is the scatter between those two runs.
  6. **Tests**: every existing assertion on `TessRetrieval` is kept and retargeted to the one class (none loosened); new tests for the TTV refusal in a multi-mission run, for `auto=False` not locking the priors of a multi-mission run (step 2's undecided behaviour), for `transitfit_options` giving TransitFit's own defaults for a TESS-only run, and for each `as_before` branch; three or more mutations caught.
  7. **Count the branches.** The number of places the one class asks `as_before` or `fit_ttv` is counted and recorded below. The 2026-12-19 note predicted about eight and the 2026-12-20 note called the fold "a deletion of about 200 lines": the result says which was true.

## Expected behaviour
For a user: nothing changes until a step says so. For the code: `retrieval.py` loses about 200 lines of duplicated pipeline and one class.

## Verification
By the dry run (step 1 to 4 must show 0 planets changed), the unit and real-data tests, and for step 5 one real TESS-only fit of a cheap planet (55 Cnc e,
0.5 h on the baseline's setup) compared with its baseline run. **Not started.** The baseline for the comparison is the one-run-per-planet scoreboard of
ADR 0023 (pass 2 was skipped), so its scatter is not measured.

## What would make this wrong
- A TESS-only behaviour that the old code had and nobody remembers (the TTV O-C step and the `spear.csv` summary have users outside this repository).
- The dry run not seeing a difference that a fit would: it covers the priors, the cut curves and the fitting mode, not the sampler, the likelihood or the
  output files. Output files need their own comparison for steps 3 and 5.
