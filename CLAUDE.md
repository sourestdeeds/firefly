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
3. **Base the feature on real papers.** SPEARNET group work is of particular
   relevance: look there first (see "Where the research is"). Check each arXiv ID
   against the arXiv API, say whether the relevant part was actually read, never
   quote values from memory, and state plainly when a choice has no published
   support.

## Layout

| Path | Role |
|---|---|
| `firefly/auto_retrieval.py` | `firefly()`, the public entry point. Builds a `FitConfig` and a `FireflyRun`. |
| `firefly/config.py` | `FitConfig`: every `firefly()` argument except the target, and the mission-dependent defaults. A unit test keeps it in step with the signature. |
| `firefly/runner.py` | `FireflyRun`: picks the pipeline and zips the output however the run ends. |
| `firefly/retrieval.py` | `Retrieval` base, `TessRetrieval` (TESS only) and `MultiRetrieval` (anything including JWST). `run_retrieval` is called here. |
| `firefly/curves.py` | `CurveSet`: split, normalise, sample and renumber filters. |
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
| `firefly/console.py` | How a run looks in a terminal: `stage()` rules, the `waiting()` firefly spinner (drawn only on a terminal, so logs do not change; `NO_COLOR` and `FIREFLY_PLAIN` turn it off) and `quiet_known_warnings()`, which leaves out four harmless third-party warnings. |
| `examples/` | One script per mode and mission (TESS, TTV, JWST, joint, ground, HST, every kind at once), each with its own work directory outside the repo (`_setup.py`); `tests/test_examples.py` checks them without a fit. |
| `firefly/alignment.py` | After a folded fit: `fold_alignment` compares each filter's own fit with the ephemeris it was folded with, `misaligned` words the warnings (ADR 0010). |
| `firefly/missions/` | `Mission` base, `TessMission`, `JwstMission`, `ExternalMission`, `FilterSet`, and the `MISSIONS` registry. |
| `firefly/archive.py` | `ArchiveCatalog` (shared instance `catalog`), download settings, target lists. |
| `firefly/prior_builder.py` | `PriorBuilder` and `priors()`. |
| `firefly/plotting/` | `density.py`, `timing.py` (O-C), `style.py`. |
| `firefly/discovery.py` | `mast`. |
| `legacy/` | The pre-rewrite driver scripts (`main.py`, `run.py`, `runray.py`, a notebook). Not supported. The archived pre-rewrite package and the parity harness were removed on 2026-12-13; they are in git history (`docs/legacy-differences.md`). |
| `docs/adr/` | Architecture decision records and their index. |
| `docs/oop-rewrite-plan.md` | The rewrite plan. |
| `docs/jwst-fitting-research.md` | Literature check, verdict per choice, limitations, next steps. |
| `docs/hst-support-notes.md` | What was learned about HST data on MAST, the Iraclis spike and the status of the HST steps. |
| `docs/roadmap.md` | The roadmap from the ADR review of 2026-12-07: what to measure first, what to fix, what to add, each with its acceptance test. `docs/review-2026-12-07.md` is the review it follows (findings F1 to F10); `docs/roadmap-2026-12-06.md` is the earlier one, kept as history. |
| `docs/future-work.md` | The earlier plan, superseded by `docs/roadmap.md`; kept for the evidence it holds. |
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

## Environment

Check what applies where you are running before copying any of this. The commands
below were worked out on one machine and several are workarounds for it.

**General**
- Python 3.11 in a gitignored `.venv`, created with `uv venv .venv --python 3.11` and
  `uv pip install --python .venv/bin/python -e .`. Python 3.15 was avoided because
  the scientific stack is unlikely to have wheels for it. Only 3.11 has been tested.
- TransitFit comes from GitHub, not PyPI (see "Updating TransitFit"). Other versions
  that matter: pandas 3.x, plus numpy, astropy, astroquery, dynesty and ldtk. This is a
  recent stack, so old pandas idioms break (see gotchas). Re-check these before
  assuming they still hold.
- Fits write to `firefly/` relative to the current directory. See "Running and
  checking a fit".

**Seen on the machine used so far** (WSL2 behind a corporate TLS-intercepting proxy;
32 cores, 62 GB). These may not apply elsewhere:
- Every uv command that downloads needed `--native-tls`.
- MAST and astroquery use `requests`, which verifies against certifi and failed here.
  Setting `REQUESTS_CA_BUNDLE` and `SSL_CERT_FILE` to
  `/etc/ssl/certs/ca-certificates.crt` fixed it. Never disable certificate
  verification or use `curl -k`. astropy ignores those variables, which is why
  `TessMission` falls back to `requests`. Without such a proxy none of this is needed.
- The GitHub CLI (`gh`) was not installed, so PRs could not be opened from a session.
  Push the branch and give the user the compare link. Check whether `gh` exists
  before assuming this.
- `unzip` was not installed; use Python's `zipfile`.
- Core count matters for `nprocs`. Extra processes only help fits with several
  TransitFit batches, which in practice means many TESS curves. A multiprocess run
  appeared to hang here, see the gotcha below.

## Updating TransitFit

The PyPI release (3.4.1) is no longer maintained (user, 2026-12-05). Firefly depends
on a **fork**, https://github.com/sourestdeeds/TransitFit-firefly (since 2026-12-11), pinned
to a commit in `pyproject.toml`, which is the only place dependencies are declared (`setup.py`
is an empty shim). The fork is SPEARNET's `6bb8ce9` plus one fix (ADR 0022: folded mode
combines P and t0 together); branch `fix/joint-folding-ephemeris`, commit `2f38e2f`, tag
`firefly-folding-1`, and its `MODIFICATIONS.md` is the GPL notice. If SPEARNET takes the fix,
move the pin back to their repository. Upstream has no tags or releases, and its `setup.cfg`
version is stale; the real one is `transitfit.__version__` (4.3.0 at commit `6bb8ce9`). To
move the pin (the project `.venv` has no `uv`: use `.venv/bin/python -m ensurepip`, then
`pip install --no-deps --force-reinstall "transitfit @ git+<url>@<sha>"`):

1. Read the upstream diff from the old commit, especially `retriever.py`,
   `_likelihood.py`, `io.py` and `output_handler.py`.
2. Change the commit hash, reinstall, and run `tests/test_transitfit_compat.py`.
3. Run the WASP-39 b fits ("Running and checking a fit") and compare.

Differences from 3.4.1 that matter here:
- The log likelihood is now `-chi2/2`; 3.4.1 returned `-chi2`, so its posteriors were
  too narrow. Do not compare uncertainties across the two.
- `ld_fit_method='exoctk'` and `'exotik'` fail to import (`pkg_resources`). Firefly
  does not use them by default.
- A direct git dependency cannot be uploaded to PyPI, so `firefly-tess` cannot be
  republished as it stands.

## Running and checking a fit

The pipeline writes to `firefly/` relative to the current directory. A directory named
`firefly` in the current directory shadows the package, so:

- run fits from a scratch directory (copy the cached archives into
  `scratch/firefly/data` to avoid re-downloading), keep driver scripts elsewhere, and
  call python with `-I`;
- never run fits from the repo root.

`firefly()` catches exceptions and archives them, so an exit code of 0 proves nothing.
Always grep the log for `Traceback` and look at the folded plots. Pass criteria used
for WASP-39 b: no traceback, `a/r*` about 11.4, inclination about 87.8, Rp/R* about
0.145, every folded panel centred at phase 0, and fitted jitter not pinned at its
limits (the jitter is `escale`, one per curve, in `output_parameters/filter_N_parameters/filter_N_summary.csv`; it is
not in `Complete_results.csv` or `summary_output.csv`). Compare the three modes (`tess`, `jwst`, `['tess', 'jwst']`) with each other
and with sourced literature values (`docs/jwst-fitting-research.md`).

exoplanet.eu streams at about 7 KB/s. Without a cached `eu.csv.gz` the first archive
refresh waits for it, so test drivers set `firefly.archive.ARCHIVE_FIRST_TIMEOUT = 5`.

## Decisions that matter, and why

- **Each instrument mode is one TransitFit filter** (boxcar bandpass in nm for JWST,
  the transmission file for TESS). In folded mode P, t0, a, inc are shared and Rp/R*
  and limb darkening are per filter. This matches the TransitFit paper.
- **Joint TESS+JWST in one run is Firefly's own extension.** No published precedent
  was found. The SPEARNET WASP-43 b paper fitted each mission separately and combined
  the results. State this wherever the joint mode is described.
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
  (`PriorBuilder.choose_orbit`; `fit_eccentricity` overrides). TESS-only and `priors()` by hand are unchanged.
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
that is done by running fits and reading the plots (see "Running and checking a fit").

`tests/test_real_data.py` runs Firefly's code on real files and checks the fixtures
against the papers they come from; `tests/fixtures/README.md` says where each fixture
came from, which are independent data (a journal table, MAST white-light products) and which
are earlier Firefly or TransitFit output (regression checks only). `tests/test_external.py`
covers external curves, `tests/test_fitting_mode.py` the mode choice and the fold-alignment
check, `tests/test_hst_reduction.py` the visit selection (and the five-orbit rule), the cache and the in-process Iraclis call against a stand-in module (no Iraclis needed), `tests/test_reduction_base.py` and `tests/test_systematics_base.py` the shared bases, `tests/test_hst.py` the WFC3 model and `HstMission` (two of its tests run real TransitFit fits
with `nprocs=2`, about 4 minutes in all). **When adding a feature, add a real-data test with a small fixture and a README
entry** (source, licence, what was done to it, the paper it is tied to), and run a
mutation check: break the code in a few places and confirm the tests fail.

## Gotchas found the hard way

- **pandas 3:** `float(<one-element Series>)` raises `TypeError`; concatenating onto an
  empty `DataFrame(columns=...)` leaves object dtype and breaks `sigma_clip`. Both were
  fixed; avoid reintroducing them.
- **TESS downloads** (`TessMission._read`) used to retry forever in a bare `except`. It is now five bounded attempts
  with a `requests` fallback and a clear error.
- **LDTk cache:** a transient network failure leaves a zero-byte `.fits`, and LDTk then
  fails with "Empty or corrupt FITS file" on every run. `_clean_ldtk_cache` deletes
  files under 2 KB before fitting.
- **`_whtlt.ecsv` layouts differ:** single `whitelight_flux` (NIRCam, MIRI), one column
  per order (`..._order_N`, NIRISS), or one set per detector (`..._NRS1`, `..._NRS2`,
  NIRSpec). `_read_whtlt` in `missions/jwst.py` handles these. For WASP-43 b programme 1224 the NRS1 flux is
  unusable (negative, +-100% scatter), so a detector failing a sanity check raises and
  the observation is skipped. Using only the good detector would need a per-detector
  bandpass, which is not implemented.
- **Units:** TransitFit `t14` is in minutes; the `a` prior is in AU; `density_scatter`
  takes cadence in seconds.
- **MAST** target names are inconsistent (`WASP-39` vs `WASP-39b`), so JWST search uses
  a wildcard on the host name.
- **Archive values:** the NASA Archive period and inclination for WASP-39 b come from a
  single source that is the outlier among published values. Do not treat Archive values
  as ground truth when comparing.
- **`pkill -f` can kill your own shell** if the pattern appears in the command line.
  Use a bracket pattern (`[t]_new.py`) or kill by PID.
- **Multiprocess hang:** with `nprocs > 1`, the forked TransitFit workers sat at 0% CPU
  for 20 to 35 minutes right after "TransitFit is spawning n_procs", with no further
  log output. Starting Python with `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  OMP_NUM_THREADS=1` fixed it: the workers ran at about 100% CPU 90 seconds later. The
  cause (BLAS threads plus fork) is assumed, not isolated. They must be set before
  numpy is imported, so Firefly can only warn (`MultiRetrieval` does).
  The old driver `legacy/main.py` set the first two for this reason.
- **Tests that spawn workers and a code tree put on `sys.path` by a relative path:** the spawned workers (macOS) import
  whatever `firefly` the interpreter's editable install points at, which may be another worktree. Unpickling then fails
  in every worker (`ModuleNotFoundError`), the pool loses its tasks and `Pool.map` waits for ever with idle workers
  (seen 2026-12-14 on `test_transitfit_fits_injected_visits_each_with_its_own_coefficients`: 3.5 hours, 0% CPU). Insert
  the code folder by **absolute** path, and run a test with `-o faulthandler_timeout=<seconds>` to see where it waits.
- **`__main__` guard with `nprocs > 1`:** on macOS (spawn) the workers re-import the
  calling script, so a driver without `if __name__ == '__main__':` runs the whole
  pipeline again in every worker (seen as a second "lightcurves were generated" in the
  log). Every driver in `~/DEV/firefly-runs/drivers` has the guard.
- **MAST outages:** MAST returned HTTP 500 for a while on 2026-12-06 and killed several
  runs at the search step. The query is now retried five times (`TessMission._query`);
  a longer outage still fails, with the real error in `firefly/Exception/`.

## Known problems, not fixed

- The `kep` (K2 names) archive is downloaded but nothing reads it. TEP was dropped
  from the download lists for the same reason (nothing reads it and its server failed
  the TLS handshake from here).
- The TESS path uses no `error_scaling` (`docs/roadmap.md`, item 2.5).
- **JWST multi-mode fits need `fitting_mode='all'` (ADR 0010).** TransitFit's folded mode
  folds filters that each saw one visit with a period nothing measured: NIRISS + G235H gave
  a/r* 11.02 folded and 11.41 in `all` mode (11.44 and 11.40 alone). `MultiRetrieval` now
  switches to `all` when there are two or more filters and none has 3 curves, and checks
  every folded multi-filter run (`firefly/alignment.py`, `fold_alignment.csv`). Joint TESS +
  JWST fits stay folded; the JWST curve used to be left about 130 s out, which was the folding
  averaging P and t0 separately and is fixed by ADR 0022 (NIRISS now within 3 s). That switch to
  `all` was justified by the old behaviour and is worth retesting; it was not changed.
  PRISM is not the cause of the old 10.49.
- `batman` imports `distutils`, so Python 3.12+ may need `setuptools` installed
  (not tested).

## Scope and limits of the JWST mode

Suitable for geometry, ephemeris and broadband depth checks. Not suitable for precision
depths or transmission spectra: the flux error is a constant estimated from the
point-to-point scatter (plus the fitted jitter), red noise and ramps are not modelled,
the bandpasses are approximate boxcars, the `_whtlt` product is an unvetted sum over all
wavelengths, and a single ephemeris is assumed across missions. Fit uncertainties are
too small to quote. Checked on WASP-39 b (NIRISS) and WASP-43 b (MIRI), all three modes each, at
nlive=800. WASP-39 b results are in `README.md` and `docs/jwst-fitting-research.md`;
WASP-43 b results and the comparison with the SPEARNET paper are in
`docs/wasp43b-report.md`. MIRI worked for limb darkening; NIRSpec is unsupported for
programme 1224 (above). Next steps are listed in
`docs/jwst-fitting-research.md`.

## Where the research is, and how to get more

Read these before re-researching. Local first:
- `docs/jwst-fitting-research.md`: the literature check, a verdict per methodological
  choice, WASP-39 b reference values tagged by provenance, limitations and next steps.
- `docs/hst-support-notes.md`: what was learned about HST data on MAST.
- The installed TransitFit source in `.venv/lib/python3.11/site-packages/transitfit/`
  (the pinned GitHub commit)
  answers most "what does this argument do" questions faster than the web. Useful
  files: `io.py` (data-path and filter parsing, how telescope/filter/epoch index the
  data), `priorinfo.py` (priors, `a` in AU, per-filter `rp`), `retriever.py` (folded
  mode, batching, `median_normalisation`), `lightcurve.py` (detrending, `escale`
  jitter), `_pipeline.py` (`run_retrieval` arguments and docstring).

External sources (arXiv ids and titles were checked against the arXiv API; the numbers
inside the papers were read by research agents, not independently re-read):
- TransitFit paper: Hayes et al., arXiv:2103.12139 (MNRAS 527, 4936). Read all of it.
  Sec 2.1 limb darkening, 2.3 TTV mode, 2.4 batching, 2.5 folded mode, 3 case studies.
- TransitFit docs: https://transitfit.readthedocs.io/ and code at
  https://github.com/SPEARNET/TransitFit. The docs were only read through a summarising
  fetch, so confirm API details against the source.
- SPEARNET papers using TransitFit (A-thano et al.): arXiv:2604.05907 (WASP-43 b,
  TESS and JWST fitted in separate runs, then combined), arXiv:2604.05570 (WASP-11 b),
  arXiv:2303.03610 (HAT-P-26 b, 1000 live points for 85 curves; published as AJ 166,
  doi 10.3847/1538-3881/acfeea). Their parameter tables are the best like-for-like
  comparison for new fits. What has been read of each (the arXiv HTML text through a
  summarising fetch tool, so numbers are as reported by it):
  - 2604.05907: the data statements, the linear ephemeris (P 0.81347406, T0
    2457423.44976) and the orbital-decay fit (dP/dE -3 +1/-1 x 10^-11 d per orbit;
    chi-squared 18.8 and 18.3, BIC 3511 and 3408, so no strong evidence of decay).
    Not read closely: the TransitFit set-up, the transmission spectrum.
  - 2604.05570: only its data statements (full tables "in machine-readable form" with the
    journal). Everything else is from an earlier agent read.
  - 2303.03610: the fitted-parameter tables and the data statements (Table 4 is the
    SPEARNET photometry, downloaded and parsed).
- Timing analysis outside TransitFit: Yang et al., arXiv:2409.07865 (MNRAS Letters 535,
  doi 10.1093/mnrasl/slae083; Kerins, Awiphan, A-thano, Priyadarshi among the authors).
  Period decay of K2-237 b from K2 and TESS timings: constant period, quadratic period
  decay and a sinusoid compared by BIC (decay 11.1, constant 25.2, delta BIC 14.1;
  P-dot -1.14 +/- 0.28 x 10^-8 d per day). It uses MCMC with a Mandel and Agol model, not
  TransitFit. Read for method only (2026-12-07); relevant to `docs/future-work.md`
  items 2 and 3 (timing statistics and orbital decay). Its caveats: the authors favour
  disc migration without excluding tides, and a multi-planet sinusoid remains possible.
- Firefly itself has no paper: https://github.com/sourestdeeds/firefly.
- JWST WASP-39 b: Feinstein et al. arXiv:2211.10493 (NIRISS), Rustamkulov et al.
  2211.10487 (PRISM), Ahrer et al. 2211.10489 (NIRCam), Alderson et al. 2211.10488
  (G395H), Carter et al. 2407.13893 (benchmark spectrum). Methods for systematics,
  errors and limb darkening.
- WASP-39 b values: Faedi 1102.1375, Maciejewski 1603.03268, Kirk 1908.02358.
  WASP-43 b values: Hellier 1104.2823, Gillon 1201.2789, Esposito 1702.03136.
- JWST pipeline white-light step:
  https://jwst-pipeline.readthedocs.io/en/latest/jwst/white_light/description.html
- dynesty FAQ (choosing nlive): https://dynesty.readthedocs.io/en/stable/faq.html
- NASA Exoplanet Archive overview pages
  (`exoplanetarchive.ipac.caltech.edu/overview/<planet>`) list which paper each
  parameter set comes from.

Practicalities when searching for more:
- Fetch tools return PDFs as binary or truncate long pages (about 100k characters).
  Try `arxiv.org/abs`, ar5iv, PMC full text (open for the Nature papers), or fetch long
  pages in parts, and say what could not be read.
- Many fetch results are summaries by an intermediary model, not raw text. Treat quotes
  as reported.
- The arXiv API (`export.arxiv.org/api/query?id_list=<id>`) is a cheap way to confirm an
  id, title, first author and year before citing.
- A list of papers citing TransitFit was not reachable through search (ADS and Google
  Scholar are not accessible this way), so ask the user for it or search arXiv for
  "TransitFit" directly.

## Literature handling

Research was done with parallel read-only agents plus an advisor review. Their output
was treated as secondhand: some papers were truncated or summarised by an intermediary,
so numbers are tagged read from a paper, from the Archive page, or not obtained. Cite
only numbers read from paper text. Check arXiv ids against the arXiv API before citing
them. Do not quote literature values from memory.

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
