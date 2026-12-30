# Firefly: project context

## The goal (owner, 2026-12-10)

**Firefly should fit a planet scientifically and accurately when the user does nothing but choose
the planet; the rest of the hard work is done for them.** It is to be achieved through verification
against published papers, and by choosing optimal priors on the basis of what has been learned from
fitting other planets. Prioritise work by how much it moves towards this, and judge a change by
whether `firefly('<planet>')`, with nothing hand-edited, gets closer to published values. How to get
there step by step is the first section of `docs/roadmap.md`.

## What it is

Firefly is a pipeline that fits transit light curves with
[TransitFit](https://github.com/SPEARNET/TransitFit). It started as TESS only and
now also fits public JWST white-light curves, HST WFC3 G141 white-light curves, Kepler, K2 and CHEOPS, and the user's own
curves, alone or jointly. It is on PyPI as `firefly-transitfit` (imported as `firefly`), with an announced release, 0.80, planned for mid-January 2027. This file
records what was learned while building and checking that, so new work does not
repeat it. User-facing docs are in `README.md` and `docs/`.

## Starting a new feature (required)

Every time work begins on a new feature, before writing code:

1. **Write an ADR** in `docs/adr/NNNN-short-name.md` from `docs/adr/template.md`:
   what the feature is, which decisions were made and why, and the expected
   behaviour. Keep it current as the work changes.
2. **Update the index** in `docs/adr/README.md` (a row for the ADR, and the
   references table). Read the index first, to find earlier decisions.
3. **Base the feature on real papers.** **Look in `docs/literature.md` first**: it lists every paper
   already read, what was read of it and what it gave, so do not re-read what is there. SPEARNET group work is of
   particular relevance (see "Where the research is" in the `firefly-verify-fit` skill). Check each arXiv ID
   against the arXiv API, say whether the relevant part was actually read, never
   quote values from memory, and state plainly when a choice has no published
   support. **Every paper you read goes into `docs/literature.md` in the same session**: one row, updated in place,
   with the passages read and how (`raw`, `agent`, `register` or `id only`), and what it gave the decision.

## Where the rest went

Seven project skills hold the reference material that does not apply to every session. They load when the task
matches their description; the rules below do not depend on them.

- `firefly-verify-fit`: running and checking a fit, the WASP-39 b pass criteria, the scope and limits of the JWST
  mode, where the research is and how to cite it, and the traps in fits, data and processes.
- `firefly-maintain`: updating the TransitFit pin, the environment, the known problems, and the traps in
  dependencies and downloads.
- `firefly-astropy`: times, positions, MAST, FITS, flags, units, as Firefly uses them.
- `astropy`: the general Astropy API, a third-party skill (K-Dense, MIT); `firefly-astropy` wins where they differ. How it was installed and is updated: `firefly-maintain`.
- `firefly-data-pipeline`: adding, changing or auditing a data source; dry runs and fixtures.
- `transit-astrophysics`: relations, degeneracies, biases, which published values are independent.
- `firefly-literature`: searching, reading, checking and recording papers.

## Rules that always apply

- Run fits from a scratch directory outside the repo, never from the repo root: a directory named `firefly` there
  shadows the package. Call python with `-I`.
- `firefly()` catches exceptions and archives them, so an exit code of 0 proves nothing. Grep the log for
  `Traceback` and look at the folded plots before calling a fit good.
- **A user's script needs no `if __name__ == '__main__':` guard and no BLAS variables for `nprocs > 1` since 0.35 (ADR 0044): Firefly's
  pools leave out the import of the main script and set the variables for the workers.** Keep the guard in every driver and test
  of this repository all the same (a test that makes a pool of its own is not covered, and a custom detrending model defined in the
  script keeps the import), and workers import whatever `firefly` is on `sys.path`: put the code folder there by absolute path.
- Cite only numbers read from a paper's text, check arXiv ids against the arXiv API, and say when a choice has
  no published support (full rules in `firefly-literature`). Look in `docs/literature.md` before reading a paper, and
  add every paper you read to it.
- **Write the acceptance test into the ADR before the runs that decide it**, and report the criteria as met or not met
  as written, even when the result is better than the criteria. A criterion that turns out to be a poor yardstick is
  recorded as failed with the reason beside it, not rewritten (ADR 0037, 0040).
- **A refactor that "changes nothing" must be shown to change nothing**: `validation/scoreboard/dry_run.py` (priors,
  curves, detrending, the call at `run_retrieval` bound with its defaults, the fitting mode and the console up to the fit, also with
  `fit_ttv`, `edit_priors=True` (`auto=False` before 0.40.0) and `curve_sample`) and `post_process_compare.py` (the console of the Results stage and what a finished run leaves behind) against a frozen
  snapshot of the previous release; and show that the comparison can fail (break a line, see it caught).
- **Every new feature and every fix updates the documentation in the same pull request** (owner, 2026-12-23); it is not finished until it does. Go through this list, and say in the pull request what was updated or why nothing needed it:
  the guide page of what changed (`docs/guide/`); pages that describe the old behaviour, found by searching `docs/`, `README.md` and `.claude/skills/` for the old words, numbers and messages; `docs/limitations.md` and `docs/troubleshooting.md` when a fix removes a limit or a new one appears; the ADR and its row in the index; `docs/roadmap.md`; and this file when a rule, a path or a default changes.
- **A change a user can see also has its fixed places** (a line in `CHANGELOG.md` under "Unreleased", in the owner's style; a new argument needs its entry in the `firefly()` docstring, which is the site's argument reference; a new warning, environment variable, mission or output file needs its line on the matching `docs/reference/` page, which `tests/test_docs.py` checks). Build with `python -m sphinx -b html -W --keep-going -n docs docs/_build/html`; show real console output only, and document Proposed ADRs as not in the code.
- **One run proves little for a shallow planet.** Before 0.52.0 HD 3167 b was reported at a/R\* 2.5 to 4.8 from one posterior: TransitFit's `Best` is the sample of highest likelihood, which leaves the prior out (ADR 0063). A run now reports the weighted median (`posterior.csv`, ADR 0065); TransitFit's tables and the verdict still hold `Best`, so **compare runs by `posterior.csv`**.
  Repeat a run before concluding, and read the per-curve levels,
  b against 1 + Rp/R\* and chi-squared per point (`validation/scoreboard/norm_arms.py`).
- **Cap the curves of a test run at about one batch for each process** (owner, 2026-12-22): `curve_sample` for 32 curves with a fixed `seed`, the same curves in every arm, when two settings are compared or a feature is shown to work. Batches run side by side, so fewer than `nprocs` of them save nothing. Not for shallow planets, which need every transit, nor for a
  last check against published values: a capped fit's wider errors hide a small bias.
- **Heavy runs only from 00:00 to 09:00 local time** (owner, 2026-12-30), as the machine is needed in the day. Short checks are all right. A long queue should wait for the window by itself and be able to restart.
- **A change judged on one set of injections is judged again on another before it is believed** (2026-12-28: a correction passed on 96 planets and failed on 96 new ones; they share the noise of only eight stars).
- **Parse every script and read every output file before merging** (a validation script which did not parse was merged, PR #238).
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
| `firefly/missions/hst_reduction.py` | `IraclisReduction(Reduction)`, `reduce_visits` and `reduce_hst`: finds the WFC3/IR G141 transit visits on MAST (`select_visits`; `dedicated` keeps at most five orbits), downloads them, runs Iraclis in this process (a dependency since 0.24; Iraclis fetches its own calibration files) and caches the reductions in `firefly/data/hst/<planet>/iraclis-<version>/`, outside the run folder (ADR 0012 revised 2026-12-13). |
| `firefly/missions/jwst_spectra.py` | A white-light curve summed from the stage 3 `x1dints` spectra where MAST's own is unusable (ADR 0061: NIRSpec NRS1, so all of G395M and the blue half of G395H): HTTP ranges, held in memory, only the csv written. `_SUMMED` in `jwst.py` lists the modes in which it was shown to be right; scored by `validation/jwst/spectra.py`. |
| `firefly/missions/kepler.py` | `KeplerMission` and `K2Mission` (ADR 0028): MAST light-curve files (PDCSAP flux, quality 0), BKJD times, long cadence smeared over its exposure; K2 is experimental (prints `K2_WARNING`). |
| `firefly/missions/cheops.py` | `CheopsMission` (ADR 0028): the public visits from DACE (`dace-query`), the default aperture, newest version of each visit, BJD in TT, the pipeline's event flags; no roll-angle terms (a known scattered-light bump in roll angle is left in). |
| `firefly/supersample.py` | The exposure smearing of long cadence data (Kipping's criterion for the number of sub-exposures, passed per filter to the TransitFit workers through an environment variable; ADR 0028). |
| `firefly/missions/systematics.py` | `TableSystematics`, the base of a mission's systematics model (ADR 0032): per-exposure facts recorded against the time while the mission reads the data and looked up again at fit time (TransitFit gives a custom model only the times and flux), a lookup that refuses an unrecorded time, pickling with the table. A subclass spells out its coefficients in `__call__` (TransitFit counts them from the signature). Only WFC3 uses it so far. |
| `firefly/missions/targets.py` | Which MAST targets are a planet's host (ADR 0056): within 10 arcsec of the star at the date (archive position at epoch 2015.5 plus proper motion), or within 60 with its name. JWST and HST use it; the name alone missed about half of the targets. |
| `firefly/missions/reduction.py` | `Reduction`, the base of a mission's reduction (ADR 0032): the cache outside the run folder keyed by the reducing software's version, the skip of what is reduced, the refusal before any download. A subclass says how to find, fetch and reduce a unit. Only Iraclis uses it so far. Files are flat in `missions/`: a mission is one file, and `<mission>_systematics.py` and `<mission>_reduction.py` sit beside it when it has them. |
| `firefly/analysis/ephemeris.py` | An ephemeris from the curves themselves (ADR 0015): a mid-time per curve with a fixed shape, a robust weighted linear fit, `shape_from_priors`. `Retrieval.centre_ephemeris` uses it for the P and t0 priors (`data_ephemeris=False` gives the archive's). `firefly/utils/binning.py` has the binning and beta shared with the density plot. `firefly/analysis/alignment.py` also has `folded_shifts` for `check_fold`. |
| `firefly/utils/` | Small helpers that import nothing from Firefly (ADR 0046 step 2; `tests/test_layout.py` checks it): `paths.py` (`DATA_DIR`), `text.py` (`plural`, `clock`, `ranges`), `binning.py`, `constants.py`, `rng.py` (`seeded_random`), `processes.py` (`default_processes`), `geometry.py` (`impact_parameter`, with the eccentricity), `jsonable.py` (`finite`: no NaN in a JSON file). |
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
edit, a quick plot of every split curve, the sensitivity numbers, the `spear.csv` row, the zip under `firefly/<fitting mode>/`, the TTV fit) the
class asks `self.as_before`, which the missions answer (`Mission.alone_as_before`). **Parity with the old TESS-only pipeline is not a
constraint (owner, 2026-12-11): TESS behaviour may change where that is an improvement.** Such a change needs its ADR and evidence that it is better (the scoreboard of ADR 0023, real-data tests), and a
version bump. The record of what already differs from the old code is `docs/legacy-differences.md`. Differences nobody intended are still bugs.
One pipeline is built (ADR 0029). What remains are the `as_before` branches, each of which goes by an edit of an attribute or of one branch, once evidence decides TESS's default.

## Decisions that matter, and why

- **Each instrument mode is one TransitFit filter** (boxcar bandpass in nm for JWST,
  the transmission file for TESS). In folded mode P, t0, a, inc are shared and Rp/R*
  and limb darkening are per filter. This matches the TransitFit paper.
- **Joint TESS+JWST in one TransitFit run is Firefly's own extension.** The SPEARNET
  WASP-43 b paper fitted each mission separately and combined the results. A joint fit
  with shared orbital parameters does have a published precedent with another code:
  Carter et al. (arXiv:2407.13893, Methods, "White Light Curve Analysis") fitted seven
  JWST white-light curves, six NGTS curves, one TESS light curve and radial velocities in
  one dynesty run (found 2026-12-15). State both wherever the joint mode is described.
- **Level bound and detrending limits.** Curves are divided by their median and the fitted level is held within 5% of 1 (`level_bound`) **by default for every fit which includes TESS, since 0.73.0** (ADR 0055, 0062), where the
  baseline is a polynomial with no limits of the user's own and no timing fit. TESS alone then has limits of 1000 e-/s as a share of the star's flux. `level_bound=False` gives raw flux and `[[-1000, 1000]]` for TESS alone.
  Without the bound `detrending_limits` resolves to `[[-1, 1]]` for several missions or any but TESS; wide limits let the polynomial run away on flux normalised to 1.
- **Period prior.** Both pipelines move the t0 prior to the transit epoch nearest the
  data and narrow P to the archive uncertainty (fixed if there is none)
  (`Retrieval.centre_ephemeris`, ADR 0004). The TESS-style prior (sigma = P x 1e-3,
  t0 at the archive epoch) let WASP-43 b land at the wrong phase on 4.3.0 (P 0.81426
  against 0.81347), and put the JWST transit at the wrong phase in joint fits.
  Skipped for `fit_ttv` (P is already fixed and the O-C uses the archive t0) and for
  `edit_priors=True` (was `auto=False`; the user's edited priors are kept, in every choice of missions since 0.40.0, ADR 0052).
- **Normalisation.** Split curves are median-normalised in Firefly, not with
  TransitFit's `median_normalisation`, which crashed on `None.flux` in 3.4.1 when there
  was more than one filter. 4.3.0 skips the empty slots; Firefly's own step is kept.
- **The normalisation constant's prior is the cause of the no-transit fits (ADR 0040, read from TransitFit's code and tested on 55 Cnc e, KELT-11 b and WASP-127 b).** TransitFit gives each curve a constant with a uniform
  prior from 0.5/max to 1.5/min of its flux, and a flat model (a planet which misses the star) scores a constant 1e7 in chi-squared; for precise photometry a transit model with a wrong constant scores worse than that, so the sampler
  sits on the plateau. `level_bound` removes it. With limits of +-1 the bound failed on two planets, and the limits were the cause (ADR 0047). `normalise_limits` is **one pair for the whole retrieval**, so a bound needs curves
  divided by their own median first. For missions other than TESS it is an option, with limits which follow the length of the curves (`Mission.trend_limit`). An entry of `external_curves` takes `exposure` in minutes.
- **Window cap (ADR 0037, 0.32.0).** `window_phase=0.15` limits each transit window to 0.15 of the period either side (never
  under 1.5 transit durations), because a whole-orbit window holds the secondary eclipse and phase curve, which a per-epoch
  quadratic cannot follow (WASP-18 b's Rp/R\* 0.0992 became 0.0975, published 0.0972). **Kept as the default by the owner
  (2026-12-19) with the caveat that the benefit is shown for one planet**: four planets fitted out of sample showed no harm and
  no benefit. Documentation must not say it improves fits in general.
- **`error_scaling` and `ldtk_uncertainty_multiplier`.** For JWST-containing fits they
  default to `True` and `10`. `error_scaling` is a per-curve jitter added in quadrature
  as a fraction of the flux, with a log-uniform prior in TransitFit 4.3.0, and the limits are set to
  `[1e-7, 1e-2]` (TransitFit's default 1e-7 to 10 is far too wide). For TESS alone `error_scaling` is an option, off by default (ADR 0084), and the multiplier is
  ignored with a note.
- **`nlive`.** The dynesty FAQ suggests about 10 live points per dimension for slice
  sampling. `nlive=50` with 19 to 34 parameters gave wrong-phase TESS and joint fits,
  two identical runs even disagreeing. 400 to 800 converged. JWST-only has few
  parameters and is insensitive. **The default is 800, what the acceptance runs use, and `nprocs=None` takes the cores less 2, at most 8 (ADR 0068)**; it was 2000 and 1, which no run had tested.
- **Folded fits combine P and t0 together (ADR 0022).** TransitFit averaged the filters' P and, separately,
  their t0, which can put a precisely timed single visit minutes off the folded curve; the fork combines
  them with their correlation and reports the same values. Check each folded run's log for "combined
  jointly from N fits"; "averaged separately" means the old method ran, with the reason.
- **Ephemeris source (ADR 0025, the owner's choice 2026-12-11).** The period and t0 priors start from ExoClock's ephemeris where it
  has the planet (closer to TESS transits from 2024 on than NASA's for 85% of 318 planets; its errors are about 2x too small and
  are inflated by 2.05 for the period prior), NASA's otherwise. A guard lets NASA replace it when the two disagree beyond 3
  (inflated) sigma and the planet's own timings favour NASA by 3 standard errors. The data ephemeris (ADR 0015) still replaces the
  prior's centre whenever its period error is smaller than the archive's width, and the sampler fits P either way. **NASA's is used outright when ExoClock's inflated error today is over 10 minutes and NASA's under half of it (ADR 0058, 0.47.0): HD 3167 b's
  priors had been an hour off, in every fit up to then.** ExoClock states
  no licence; the output cites Kokori et al. `ephemeris_source='nasa'` is the earlier behaviour.
- **Eccentricity (ADR 0020, the owner's choice 2026-12-10).** A transit cannot measure `e`, so a fit with
  JWST or external curves fixes a circular orbit when the NASA `e` is under 2.45 times its error
  (`PriorBuilder.choose_orbit`; `fit_eccentricity` overrides). `priors()` by hand is unchanged. **A TESS-only fit fixes a circular
  orbit unless `fit_eccentricity=True` (ADR 0039, owner 2026-12-19, 0.34.0)**: transits alone cannot measure `e`, and the free `e` of 0.079 +- 0.020 for WASP-12 b
  (archive 0.0447) put its a/R* and i outside the published ranges; circular, both are inside. The evidence is offline MAP fits and real fits of WASP-12 b and WASP-4 b. **Except (ADR 0066): where NASA has an `e` of 2.45 errors or more that is no tide (w within 30 degrees of 270 and e under 0.1) and that moves a/R\* by 3% or more, the circular orbit with the same transit is fitted and the posterior converted** (`PriorBuilder.archive_orbit`, `utils/geometry.circular_twin`, `posterior.convert`; `orbit.json`). **Never hold a non-zero `e` in a folded TransitFit fit:** its last stage fixes t0, and for an eccentric orbit t0, b and a/R\* are tied.
- **The width of the a/R\* prior (ADR 0051, an option, off by default).** `a_prior_width='star'` takes centre and width from the host (Kepler's third law; floors of 5% in mass and 4.2% in radius), as the published fits of 55 Cnc e and HD 3167 b do. A
  tight prior makes a/R\* look right by itself: judge it by Rp/R\*, b and the pull of the posterior, never by a/R\*. The default stays 20%: its acceptance runs (2026-12-22) did not meet criteria 1 and 2.
- **Curve sampling.** `curve_sample` samples within each filter
  (at least one curve per filter) so a filter can never be dropped.
- **Density plots** are per filter (`read_fitted_lc` and `density_scatter` take
  `filter_idx`, `epochs`, `suffix`; defaults reproduce the TESS behaviour). Missions are
  never pooled because their scatter and cadence differ by about 10x.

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

## Working conventions (from the user)

- Do not commit or push unless asked. Use a branch, not `main`. Split TESS-pipeline
  repairs from feature work where possible. The owner's standing instruction since 2026-12-13, repeated 2026-12-19, is to
  merge what is ready: open a pull request with `gh api repos/<owner>/<repo>/pulls` (`gh pr` is refused in this
  environment), say what was and was not verified in its body, and merge with a merge commit when the checks it depends on
  have been read. **No `Co-Authored-By` or "generated with" lines in commits or pull requests** (user, 2026-12-11).
- **Stage named files, never `git add -A` or a directory** (an untracked figure was swept into a pull request that way,
  PR #95), and **never `git stash`** in this repository (two old stashes exist; a `pop` with nothing stashed applies the stale
  one). Use `git worktree add` for a second branch.
- **Bump the version with every change that is released** (user, 2026-12-06). It lives
  in one place, `__version__` in `firefly/__init__.py`; `pyproject.toml` reads it.
  Follow semantic versioning and name the commit type in the commit message
  (`feat:`, `fix:`, `chore:`, `docs:`, `test:`, `refactor:`):
  - `fix:` raises the patch number (0.10.0 to 0.10.1).
  - `feat:` raises the minor number and resets the patch (0.10.1 to 0.11.0).
  - A breaking change (removed or renamed public function, changed output) raises the
    minor number while the version is below 1.0, and the major number from 1.0.
  - `chore:`, `docs:`, `test:` and `refactor:` with no change to behaviour leave it
    alone, unless they ship alongside one of the above, in which case the highest bump
    wins once per pull request.
  Say the new version and the reason in the pull request description. Do not tag or
  publish a release unless asked: **publishing a GitHub release with a tag `v<version>` uploads it to PyPI** (`release.yml`).
- **User-facing pages are written in the owner's style** (owner, 2026-12-23): the README, the `docs/*.md` for users, `docs/guide/`, `docs/reference/`, `examples/README.md`. ADRs and dated reports are records and keep theirs. The samples are the
  README and the `firefly()` docstring at `00e1885`, and the owner's Bath dissertation; the pages to imitate are `docs/guide/queue.md` (approved) and `docs/checking-a-fit.md`.
  - Open with a short paragraph on the purpose, then the detail. Where something has steps, list them first and then explain each.
  - Full, connected, fairly formal British sentences. The purpose comes before the step ("To prevent this, we can ..."), and each choice has its reason.
  - "We" when walking the reader through something, "the user" for what the user does or provides; "I" only in the README's introduction.
  - Talk through a plot or an output ("we can see that"), with careful words where it is not certain ("suggests", "likely").
  - "lightcurves" and "epochs"; a term is explained in brackets where it is first used; papers by author and year.
  - No bold for emphasis, and no version or ADR notes in the middle of a sentence: put them at the end of the paragraph.
  - Console output is copied by a script, never retyped, and no fact, number or threshold changes with the wording.
- README style: `#` headings, a prose paragraph, a Python example, then real console
  output. Example output in the README must be real pipeline output.
- **Plan with the advisor, check each finished class or function with it before writing
  the next piece, and review all the code with it before committing** (user, 2026-12-06
  and 2026-12-07). Commit and push a pull request only after the verification runs it
  depends on have finished and been read.
- Be explicit about what was and was not verified; do not report a fit as good from the
  exit code alone.
- **A blog post for each day of work on Firefly** (owner, 2026-12-25), on their website: the repository `sourestdeeds/sourestdeeds.github.io`, served from `main` (a clone is in `~/DEV/portfolio/`; if it is not attached
  to the session, ask). One post for a day on which something was learned or released, none for a day without; written at the end of the day and dated with it, never backdated.
  - **What:** one or two questions of the day and what was found, for a reader who does not know the code: why it was looked at, how it was tested, the result with its numbers, what was not met, what is next. 400 to 900
    words, with one figure from the day's own runs. Not a list of pull requests.
  - **Style:** the owner's own, as for the user pages of the docs (the sample is `git show 00e1885:README.md`, and `docs/guide/queue.md`): purpose first, full and fairly formal British sentences, terms defined in brackets on
    first first use, "we" when walking the reader through something, papers by author and year, no bold for emphasis, no marketing.
    Titles and headings are plain ("Testing the Errors of a Fit"; Method, Results, Next steps) and not catchy. No sayings, metaphors, one-line punches or sentences which open with "But" (approved by the owner, 2026-12-30).
    Where a later result changes an earlier post, a short dated update note at its top links to the newer one.
  - **True:** every number from a run, an ADR or a paper that was read; results that failed are told as such. Nothing private (paths, keys, addresses, other people's work without their name).
  - **How:** `_posts/YYYY-MM-DD-firefly-<topic>.md`, with the front matter of the post before it (`categories: [Firefly]`, `permalink: /blog/:title/`), pictures in `photos/firefly/` with alt text, under about 200 kB. Build it with
    Jekyll, look at it at phone and desktop width, publish it, and check the live page.
- **Long papers may be skimmed by cheap subagents** (Haiku, one page range each, read-only, told to quote exactly with page
  numbers); the lead then checks the quotes that carry weight against the extracted text and records the paper in
  `docs/literature.md` as `agent`, naming which quotes were checked. An agent's inference is not the paper's statement
  (one report suggested a link to our failure mode that the text does not make).
- Keep scripts and scratch runs outside the repo, runs in `~/DEV/firefly-runs/<name>` (the user watches output there) and
  throwaway files in the scratchpad; never leave generated `firefly/` output in the working tree.
- **Long fits run from a frozen snapshot** (`git worktree add --detach ~/DEV/firefly-snap-<name> <sha>`, the run script
  asserting `firefly.__file__` and `__version__`), one fit at a time, so that editing the package while they run changes
  nothing (workers import whatever `firefly` is on `sys.path`). Do not edit the package while a dry run or a test that
  reads the working tree is running. Scheduled follow-ups read the results after the run (the machine sleeps with the lid
  closed even under Amphetamine: compare CPU time with wall time).
