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
now also fits public JWST white-light curves, alone or jointly with TESS. This file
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

Two project skills hold the reference material that does not apply to every session. They load when the task
matches their description; the rules below do not depend on them.

- `firefly-verify-fit`: running and checking a fit, the WASP-39 b pass criteria, the scope and limits of the JWST
  mode, where the research is and how to cite it, and the traps in fits, data and processes.
- `firefly-maintain`: updating the TransitFit pin, the environment, the known problems, and the traps in
  dependencies and downloads.

## Rules that always apply

- Run fits from a scratch directory outside the repo, never from the repo root: a directory named `firefly` there
  shadows the package. Call python with `-I`.
- `firefly()` catches exceptions and archives them, so an exit code of 0 proves nothing. Grep the log for
  `Traceback` and look at the folded plots before calling a fit good.
- Any driver or test that uses `nprocs > 1` needs an `if __name__ == '__main__':` guard (macOS spawns workers that
  re-import the script), and workers import whatever `firefly` is on `sys.path`: put the code folder there by
  absolute path.
- Cite only numbers read from a paper's text, check arXiv ids against the arXiv API, and say when a choice has
  no published support (full rules in `firefly-verify-fit`). Look in `docs/literature.md` before reading a paper, and
  add every paper you read to it.

## Layout

| Path | Role |
|---|---|
| `firefly/auto_retrieval.py` | `firefly()`, the public entry point. Builds a `FitConfig` and a `FireflyRun`. |
| `firefly/config.py` | `FitConfig`: every `firefly()` argument except the target, and the mission-dependent defaults. A unit test keeps it in step with the signature. |
| `firefly/runner.py` | `FireflyRun`: picks the pipeline and zips the output however the run ends. |
| `firefly/retrieval.py` | `Retrieval` base, `TessRetrieval` (TESS only) and `MultiRetrieval` (anything including JWST). `run_retrieval` is called here. |
| `firefly/curves.py` | `CurveSet`: split, normalise, sample and renumber filters; `capped_window` stops a transit window from reaching past 0.15 of the period (ADR 0037). |
| `firefly/results.py` | `FitResults`, `read_fitted_lc`, summary csv tables. |
| `firefly/hst.py` | WFC3 spatial-scan systematics (Eq. 29 of the TransitFit paper) as a picklable TransitFit custom detrending model, `Wfc3Systematics`, plus the orbit trimming (ADR 0011). Used through an external entry with `systematics: 'wfc3'`. |
| `firefly/hst_reduction.py` | `reduce_hst`: finds a planet's WFC3/IR G141 transit visits on MAST, fetches the calibration files over verified TLS, runs the user's own Iraclis in a subprocess with the network closed, and writes an `external_curves` json (ADR 0012). Iraclis is never imported or a dependency. `_iraclis_export.py` is run by Iraclis' interpreter to write the csv. |
| `firefly/ephemeris_source.py` | Whose ephemeris the priors start from (ADR 0025): ExoClock's where it has the planet, NASA's otherwise, and the guard that lets NASA replace it when both disagree and the planet's own timings favour NASA. `firefly(ephemeris_source=...)`. The ExoClock download and cache are in `archive.py`. |
| `firefly/missions/hst.py` | `HstMission` (`mission='hst'`, ADR 0032): presplit only (a visit is never cut), `timed = False` (not timed for the data ephemeris), owns the `Wfc3Systematics` model, one filter in Iraclis' white-light band; the LDTk multiplier is 10 when `'hst'` is in the missions; `FitConfig.hst_visits` names visits; WFC3 is no longer an external-curves entry (`systematics` is refused). |
| `firefly/missions/hst_systematics.py` | Eq. 29 of the TransitFit paper as a picklable TransitFit custom detrending model, `Wfc3Systematics(TableSystematics)`, plus the orbit trimming (`trim_visit`, ADR 0011). |
| `firefly/missions/hst_reduction.py` | `IraclisReduction(Reduction)`, `reduce_visits` and `reduce_hst`: finds the WFC3/IR G141 transit visits on MAST (`select_visits`; `dedicated` keeps at most five orbits), downloads them, runs Iraclis in this process (a dependency since 0.24; Iraclis fetches its own calibration files) and caches the reductions in `firefly/data/hst/<planet>/iraclis-<version>/`, outside the run folder (ADR 0012 revised 2026-12-13). |
| `firefly/missions/kepler.py` | `KeplerMission` and `K2Mission` (ADR 0028): MAST light-curve files (PDCSAP flux, quality 0), BKJD times, long cadence smeared over its exposure; K2 is experimental (prints `K2_WARNING`). |
| `firefly/missions/cheops.py` | `CheopsMission` (ADR 0028): the public visits from DACE (`dace-query`), the default aperture, newest version of each visit, BJD in TT, the pipeline's event flags; no roll-angle terms (a known scattered-light bump in roll angle is left in). |
| `firefly/supersample.py` | The exposure smearing of long cadence data (Kipping's criterion for the number of sub-exposures, passed per filter to the TransitFit workers through an environment variable; ADR 0028). |
| `firefly/missions/systematics.py` | `TableSystematics`, the base of a mission's systematics model (ADR 0032): per-exposure facts recorded against the time while the mission reads the data and looked up again at fit time (TransitFit gives a custom model only the times and flux), a lookup that refuses an unrecorded time, pickling with the table. A subclass spells out its coefficients in `__call__` (TransitFit counts them from the signature). Only WFC3 uses it so far. |
| `firefly/missions/reduction.py` | `Reduction`, the base of a mission's reduction (ADR 0032): the cache outside the run folder keyed by the reducing software's version, the skip of what is reduced, the refusal before any download. A subclass says how to find, fetch and reduce a unit. Only Iraclis uses it so far. Files are flat in `missions/`: a mission is one file, and `<mission>_systematics.py` and `<mission>_reduction.py` sit beside it when it has them. |
| `firefly/ephemeris.py` | An ephemeris from the curves themselves (ADR 0015): a mid-time per curve with a fixed shape, a robust weighted linear fit, `shape_from_priors`. `Retrieval.centre_ephemeris` uses it for the P and t0 priors (`data_ephemeris=False` gives the archive's). `firefly/binning.py` has the binning and beta shared with the density plot. `firefly/alignment.py` also has `folded_shifts` for `check_fold`. |
| `firefly/console.py` | How a run looks in a terminal: `stage()` rules, the `waiting()` firefly spinner (drawn only on a terminal, so logs do not change; `NO_COLOR` and `FIREFLY_PLAIN` turn it off) and `quiet_known_warnings()`, which leaves out three harmless third-party warnings. |
| `firefly/flicker.py`, `styling.py`, `workers.py`, `results_block.py` | The firefly's flash model (private random stream, thread-safe); one colour role per kind of line and the stdout stand-in that applies it; quiet worker processes (a pool initializer sends each worker's output to `worker_logs/`, the parent counts batches from those files); the Results block, the fit beside the archive (ADR 0038). |
| `examples/` | One script per mode and mission (TESS, TTV, JWST, joint, ground, HST, every kind at once), each with its own work directory outside the repo (`_setup.py`); `tests/test_examples.py` checks them without a fit. |
| `firefly/alignment.py` | After a folded fit: `fold_alignment` compares each filter's own fit with the ephemeris it was folded with, `misaligned` words the warnings (ADR 0010); and, for every fit, `curve_levels` and `wrong_level`, which warn about curves whose median is more than 5% from 1 (ADR 0034). |
| `firefly/missions/` | `Mission` base, `TessMission`, `JwstMission`, `ExternalMission`, `FilterSet`, and the `MISSIONS` registry. |
| `firefly/archive.py` | `ArchiveCatalog` (shared instance `catalog`), download settings, target lists. |
| `firefly/prior_builder.py` | `PriorBuilder` and `priors()`. |
| `firefly/plotting/` | `density.py` (with the t1/t4 lines and the star and planet inset, ADR 0036), `system.py` (what the inset shows and where each number comes from: fit, archive or illustrative), `orbit.py` (the orbit as Earth sees it, for the inset), `textures.py` (the procedural pictures of the star, planet and Earth), `timing.py` (O-C), `style.py`. |
| `firefly/discovery.py` | `mast`. |
| `legacy/` | The pre-rewrite driver scripts (`main.py`, `run.py`, `runray.py`, a notebook). Not supported. The archived pre-rewrite package and the parity harness were removed on 2026-12-13; they are in git history (`docs/legacy-differences.md`). |
| `docs/adr/` | Architecture decision records and their index. |
| `docs/jwst-fitting-research.md` | Literature check, verdict per choice, limitations (its next steps live in the roadmap). |
| `docs/hst-support-notes.md` | What was learned about HST data on MAST, the Iraclis spike and what the TransitFit authors did (HST is now `mission='hst'`, ADR 0032). |
| `docs/literature.md` | **The index of every paper read**: arXiv ID (API-checked), what was read and how, what it gave, where it is recorded. Add to it whenever you read a paper. |
| `docs/priors-in-the-literature.md` | How fifteen published transit fits choose their priors, each entry tagged with where it was read; the evidence for the stage 2 rule ADRs. |
| `docs/roadmap.md` | The one roadmap (rewritten 2026-12-15): the goal, where we are, the stages and their state, what is next, and the open items carried over from the earlier plans. `docs/review-2026-12-07.md` is the evidence audit of ADRs 0001 to 0015 that the 2026-12-07 plan followed. |
| `docs/transitfit-4-review.md` | What TransitFit 4.3.0 adds over 3.4.1 and which of it Firefly could use. |
| `docs/images/` | Example density plots used in the README. |

To add a telescope: subclass `Mission` (`fetch`, and `from_config` /
`density_cadence` if the defaults do not fit) and add it to `MISSIONS`.

`mission='tess'` (the default) takes `TessRetrieval`, which was built to behave as the
original code did. **Parity with the old TESS-only pipeline is not a constraint (owner,
2026-12-11), and the parity tests and the archived old code were removed on 2026-12-13:
TESS behaviour may change where that is an improvement.** Such a change needs its ADR and
evidence that it is better (the scoreboard of ADR 0023, real-data tests), and a version bump.
The record of what already differs from the old code is `docs/legacy-differences.md`.
Differences nobody intended are still bugs. **The aim is one pipeline, not two (owner,
2026-12-13): `TessRetrieval` is to be folded into `MultiRetrieval` so that TESS-only is just
the one-mission case and no code is duplicated** (ADR 0029).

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
- **Detrending limits.** `firefly(detrending_limits=None)` resolves to
  `[[-1000, 1000]]` for TESS and `[[-1, 1]]` when JWST is included. The wide TESS
  limits let the polynomial run away on flux normalised to 1, giving a steep line.
- **Period prior.** Both pipelines move the t0 prior to the transit epoch nearest the
  data and narrow P to the archive uncertainty (fixed if there is none)
  (`Retrieval.centre_ephemeris`, ADR 0004). The TESS-style prior (sigma = P x 1e-3,
  t0 at the archive epoch) let WASP-43 b land at the wrong phase on 4.3.0 (P 0.81426
  against 0.81347), and put the JWST transit at the wrong phase in joint fits.
  Skipped for `fit_ttv` (P is already fixed and the O-C uses the archive t0) and for
  `auto=False` (the user's edited priors are kept).
- **Normalisation.** Split curves are median-normalised in Firefly, not with
  TransitFit's `median_normalisation`, which crashed on `None.flux` in 3.4.1 when there
  was more than one filter. 4.3.0 skips the empty slots; Firefly's own step is kept.
- **`error_scaling` and `ldtk_uncertainty_multiplier`.** For JWST-containing fits they
  default to `True` and `10`. `error_scaling` is a per-curve jitter added in quadrature
  as a fraction of the flux, with a log-uniform prior in TransitFit 4.3.0, and the limits are set to
  `[1e-7, 1e-2]` (TransitFit's default 1e-7 to 10 is far too wide). The TESS-only path
  ignores both and prints a note.
- **`nlive`.** The dynesty FAQ suggests about 10 live points per dimension for slice
  sampling. `nlive=50` with 19 to 34 parameters gave wrong-phase TESS and joint fits,
  two identical runs even disagreeing. 400 to 800 converged. JWST-only has few
  parameters and is insensitive.
- **Folded fits combine P and t0 together (ADR 0022).** TransitFit averaged the filters' P and, separately,
  their t0, which can put a precisely timed single visit minutes off the folded curve; the fork combines
  them with their correlation and reports the same values. Check each folded run's log for "combined
  jointly from N fits"; "averaged separately" means the old method ran, with the reason.
- **Ephemeris source (ADR 0025, the owner's choice 2026-12-11).** The period and t0 priors start from ExoClock's ephemeris where it
  has the planet (closer to TESS transits from 2024 on than NASA's for 85% of 318 planets; its errors are about 2x too small and
  are inflated by 2.05 for the period prior), NASA's otherwise. A guard lets NASA replace it when the two disagree beyond 3
  (inflated) sigma and the planet's own timings favour NASA by 3 standard errors. The data ephemeris (ADR 0015) still replaces the
  prior's centre whenever its period error is smaller than the archive's width, and the sampler fits P either way. ExoClock states
  no licence; the output cites Kokori et al. `ephemeris_source='nasa'` is the earlier behaviour.
- **Eccentricity (ADR 0020, the owner's choice 2026-12-10).** A transit cannot measure `e`, so a fit with
  JWST or external curves fixes a circular orbit when the NASA `e` is under 2.45 times its error
  (`PriorBuilder.choose_orbit`; `fit_eccentricity` overrides). `priors()` by hand is unchanged. **A TESS-only fit fixes a circular
  orbit unless `fit_eccentricity=True` (ADR 0039, owner 2026-12-19, 0.34.0)**: transits alone cannot measure `e`, and the free `e` of 0.079 +- 0.020 for WASP-12 b
  (archive 0.0447) put its a/R* and i outside the published ranges; circular, both are inside. The evidence is offline MAP fits and real fits of WASP-12 b and WASP-4 b.
- **Curve sampling.** In `MultiRetrieval`, `curve_sample` samples within each filter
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
and columns Firefly reads. Run `python -I -m pytest <repo>/tests` from anywhere. The four slow real TransitFit fits (two in `tests/test_hst.py`, two in `tests/test_transitfit_compat.py`) carry the `slow` marker: `-m 'not slow'` is the quick run (about 2 minutes), and the full suite (about 8 minutes) runs before every merge. pytest
is not a project dependency; install it into the venv. Neither validates a real fit:
that is done by running fits and reading the plots (see "Running and checking a fit" in the `firefly-verify-fit` skill).

`tests/test_real_data.py` runs Firefly's code on real files and checks the fixtures
against the papers they come from; `tests/fixtures/README.md` says where each fixture
came from, which are independent data (a journal table, MAST white-light products) and which
are earlier Firefly or TransitFit output (regression checks only). `tests/test_external.py`
covers external curves, `tests/test_fitting_mode.py` the mode choice and the fold-alignment
check, `tests/test_hst_reduction.py` the visit selection (and the five-orbit rule), the cache and the in-process Iraclis call against a stand-in module (no Iraclis needed), `tests/test_reduction_base.py` and `tests/test_systematics_base.py` the shared bases, `tests/test_hst.py` the WFC3 model and `HstMission` (two of its tests run real TransitFit fits
with `nprocs=2`, about 4 minutes in all). **When adding a feature, add a real-data test with a small fixture and a README
entry** (source, licence, what was done to it, the paper it is tied to), and run a
mutation check: break the code in a few places and confirm the tests fail.

## Working conventions (from the user)

- Do not commit or push unless asked. Use a branch, not `main`. Split TESS-pipeline
  repairs from feature work where possible.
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
  publish a release unless asked.
- README style: `#` headings, a prose paragraph, a Python example, then real console
  output. Example output in the README must be real pipeline output.
- **Plan with the advisor, check each finished class or function with it before writing
  the next piece, and review all the code with it before committing** (user, 2026-12-06
  and 2026-12-07). Commit and push a pull request only after the verification runs it
  depends on have finished and been read.
- Be explicit about what was and was not verified; do not report a fit as good from the
  exit code alone.
- Keep scripts and scratch runs outside the repo (`/tmp`); never leave generated
  `firefly/` output in the working tree.
