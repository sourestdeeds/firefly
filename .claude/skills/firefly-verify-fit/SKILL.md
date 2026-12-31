---
name: firefly-verify-fit
description: Use when running a Firefly fit, reading its console, verdict, zip or plots, judging whether the fit is right, or comparing its values with published ones already in the register. Covers what to read first, the verdict and the automatic repair, the pass criteria for WASP-39 b, the limits of the JWST mode, which key papers to compare with, and the traps that make a fit look fine when it is not. Not for finding or reading new papers (firefly-literature) or the physics behind a value (transit-astrophysics).
---

# Verifying a Firefly fit against the literature

Moved here from CLAUDE.md so it loads only when a fit is run or checked. The rules that apply to every
session (never run fits from the repo root, an exit code of 0 proves nothing) stay in CLAUDE.md.

## Running and checking a fit

The pipeline writes to `firefly_runs/` relative to the current directory. A directory named
`firefly` in the current directory shadows the package, so:

- run fits from a scratch directory (copy the cached archives into
  `scratch/firefly_runs/data` to avoid re-downloading), keep driver scripts elsewhere, and
  call python with `-I`;
- never run fits from the repo root.

`firefly()` catches exceptions and archives them, so an exit code of 0 proves nothing.
Always grep the log for `Traceback` and look at the folded plots. Pass criteria used
for WASP-39 b: no traceback, `a/r*` about 11.4, inclination about 87.8, Rp/R* about
0.145, every folded panel centred at phase 0, and fitted jitter not pinned at its
limits (the jitter is `escale`, one per curve, in `output_parameters/filter_N_parameters/filter_N_summary.csv`; it is
not in `Complete_results.csv` or `summary_output.csv`). Compare the three modes (`tess`, `jwst`, `['tess', 'jwst']`) with each other
and with sourced literature values (`docs/jwst-fitting-research.md`).

**What the run says about itself** (0.50.0). Before the fit, `Transit in the data: TESS, depth ..., S/N ...` or a warning under 7.1 (`preflight.json`, ADR 0054), and a line if the
transit had to be looked for (ADR 0060). At the end a verdict, also in `verdict.json` (ADR 0049): `no valid solution`, `questionable solution` or `no inconsistency found`. Runs of 0.38 to 0.49 and the ADRs
of those days say `do not use`, `caution` and `no problem found` for the same three. **The best grade is not "right"**: 11 of 29 fits far from the published values got it (4 of them, KELT-11 b, by the yardstick's fault).
A TESS fit that lost a transit which is in the data is **fitted once more with `level_bound=0.05`** (`repair=True`, ADR 0057): two zips, the first with `failed` in its name, and `repair.json` in the
second. Read the second as the result, and use `repair=False` in an experiment that compares settings.

**What to read first in a finished fit** (the failures that look fine on the console, in the order they were found):
1. **The zip's `curve_levels.csv` and the warning of ADR 0034.** Curves whose fitted, detrended median is more than 5% from 1 mean a
   flat model: the fit found no transit. Check `b = a/R* cos i` against `1 + Rp/R*` (above it, the planet misses the star).
   Cause: the normalisation constant's wide prior against TransitFit's flat-model penalty (ADR 0040). Remedy: `level_bound=0.05` (ADR 0055; TESS alone, off by default while its pairs of runs are read), which gave the transit
   back in every run tried (ADR 0047).
2. **The folded plot's chi-squared per point** (`validation/scoreboard/norm_arms.py` prints the rest): TESS-only fits have no
   jitter term, so 2 to 3 per point means that the errors are too small by its square root (1.4 to 1.7 times) and any significance is over-stated by as much.
3. **Per-sector flux levels.** TESS sectors of one star can differ by 1 to 3% in median flux; `normalise_limits` is one pair for
   the whole retrieval, so a bound round the median of all curves excludes the true level of an outlying sector. `level_bound` divides each curve by its own median first, so it does not have this problem.
4. **Repeat before concluding, for a shallow planet.** Read `output_parameters/posterior.csv` (the median and its two errors, 0.52.0, ADR 0065), not `Best` of TransitFit's tables, which moves by chance along the a/R*-inclination-b degeneracy (ADR 0063). In an older zip read `results_with_asymmetric_errors.csv`: a `Best` with nearly all of its error on one side is in the tail
   (HD 3167 b: two runs of three at b 0.83, same code and settings, and four of four at b 0.74 to 0.87 once the start time was right, `~/DEV/firefly-runs/hd3167_1222/report.txt`); 55 Cnc e's geometry (a/R* 2.61 and i 73 against 3.52 and
   84.65) is still unexplained after the normalisation is fixed.
5. **The published yardstick.** `~/DEV/firefly-runs/scoreboard/ps_all.csv` holds every published row of the NASA table (median and
   1.4826 x the MAD as the spread; a spread of 0 happens when most rows are one number: use half the range and say so; the range
   is the fairer test). Archive values are often one source: do not treat them as truth.

exoplanet.eu streams at about 7 KB/s. Without a cached `eu.csv.gz` the first archive
refresh waits for it, so test drivers set `firefly.prior.archive.ARCHIVE_FIRST_TIMEOUT = 5` (`firefly.archive` before 0.68.0).

## Scope and limits of the JWST mode

Suitable for geometry, ephemeris and broadband depth checks. Not suitable for precision
depths or transmission spectra: the flux error is a constant estimated from the
point-to-point scatter (plus the fitted jitter), red noise and ramps are not modelled,
the bandpasses are approximate boxcars, the `_whtlt` product is an unvetted sum over all
wavelengths, and a single ephemeris is assumed across missions. Fit uncertainties are
too small to quote. Checked on WASP-39 b (NIRISS) and WASP-43 b (MIRI), all three modes each, at
nlive=800. WASP-39 b results are in `README.md` and `docs/jwst-fitting-research.md`;
WASP-43 b results and the comparison with the SPEARNET paper are in
`docs/wasp43b-report.md`. MIRI worked for limb darkening. NIRSpec G395H is fitted as two filters, NRS1 (2725 to 3716 nm, summed from the spectra since 0.54.0, ADR 0061) and NRS2 (3829 to
5172 nm, MAST's curve), and G395M from NRS1. If the spectra cannot be read NRS2 is used alone and the run says so. Next steps are in `docs/roadmap.md`.

## Where the research is, and how to get more

Read these before re-researching. Local first:
- **`docs/literature.md`: the index of every paper read** (arXiv ID checked against the API, what was read and how,
  what it gave, where it is recorded). Start here. Add a row, or update the paper's row, whenever you read something.
- `docs/jwst-fitting-research.md`: the literature check, a verdict per methodological
  choice, WASP-39 b reference values tagged by provenance, limitations and next steps.
- `docs/hst-support-notes.md`: what was learned about HST data on MAST.
- `docs/literature-review-2026-12-21.md`: what limits the precision; `docs/priors-in-the-literature.md`: how published fits choose priors (two passes, 23 papers). The TransitFit authors' own prior
  tables are in the Manchester thesis, Tables B.1 (WASP-127 b: inclination 20% of the value, t0 0.007 d, P 1e-3 P: Firefly's
  defaults) and C.1 (WASP-126 b, TESS: inclination 1%, a/R* 8%, circular).
- `validation/scoreboard/`: the tools that read and compare runs (see `firefly-layout`).
- The installed TransitFit source in `.venv/lib/python3.11/site-packages/transitfit/`
  (the pinned GitHub commit)
  answers most "what does this argument do" questions faster than the web. Useful
  files: `io.py` (data-path and filter parsing, how telescope/filter/epoch index the
  data), `priorinfo.py` (priors, `a` in AU, per-filter `rp`), `retriever.py` (folded
  mode, batching, `median_normalisation`), `lightcurve.py` (detrending, `escale`
  jitter), `_pipeline.py` (`run_retrieval` arguments and docstring).

The papers a new fit is most often compared with (ids checked against the arXiv API; **what was read of each, and how, is in its row of `docs/literature.md`**, not here):
- TransitFit: Hayes et al., arXiv:2103.12139 (MNRAS 527, 4936). Sec 2.1 limb darkening, 2.3 TTV mode, 2.4 batching, 2.5 folded mode, 3 case studies.
  Docs: https://transitfit.readthedocs.io/; confirm API details against the installed source.
- SPEARNET papers using TransitFit (A-thano et al.): arXiv:2604.05907 (WASP-43 b, TESS and JWST fitted in separate runs, then combined), arXiv:2604.05570 (WASP-11 b),
  arXiv:2303.03610 (HAT-P-26 b, 1000 live points for 85 curves). Their parameter tables are the best like-for-like comparison.
- Timing: Yang et al., arXiv:2409.07865 (K2-237 b, its own MCMC, not TransitFit); Adams et al., arXiv:2404.07339 (the test behind `period_change`, ADR 0053).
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

## Literature handling

Cite only numbers read from a paper's text, check arXiv ids against the arXiv API, never quote from memory, and record every paper read in `docs/literature.md` in the same session as `raw`, `agent`, `register` or
`id only`. How to search, extract, split the reading and check quotes is in the `firefly-literature` skill.

## Traps found the hard way (fits, data and processes)

- **`_whtlt.ecsv` layouts differ:** single `whitelight_flux` (NIRCam, MIRI), one column
  per order (`..._order_N`, NIRISS), or one set per detector (`..._NRS1`, `..._NRS2`,
  NIRSpec). `_read_whtlt` in `missions/jwst.py` handles these. The NRS1 flux is
  unusable (negative, +-100% scatter) in every G395H product read, so a detector that fails the sanity check is left out and the other is
  fitted with its own band (`_DETECTOR_BAND`); the observation is skipped only if no detector is usable or the band is not known.
- **Units:** TransitFit `t14` is in minutes; the `a` prior is in AU; `density_scatter`
  takes cadence in seconds.
- **MAST** target names are inconsistent (`WASP-39`, `WASP-39b`, `BD+01-316` for WASP-76), so JWST and HST are searched by position with the proper motion, and by name
  (ADR 0056). The old wildcard on the host name also matched other stars (`WASP-12*` and WASP-121).
- **Archive values:** the NASA Archive period and inclination for WASP-39 b come from a
  single source that is the outlier among published values. Do not treat Archive values
  as ground truth when comparing.
- **A comparison tool must be shown to fail.** The first dry-run baseline had its console cut before the Fitting stage (the log was
  read unflushed) and compared two truncated logs as "same". Break a line on purpose and see the tool report it before trusting
  "identical".
- **`git add <directory>` stages untracked files in it.** Name the files.
- **`pkill -f` can kill your own shell** if the pattern appears in the command line.
  Use a bracket pattern (`[t]_new.py`) or kill by PID.
- **A killed worker no longer hangs a fit (0.34.1):** `multiprocessing.Pool.map` waits for ever for a task whose worker was killed
  (an out-of-memory kill); `PoolProxy` maps with `map_async`, checks exit codes once a second and raises `WorkerDied` naming the
  signal. `AsyncResult.wait(timeout)` returns None whether or not it is ready: test `.ready()`, never the return value.
- **Multiprocess hang (not reproduced since):** with `nprocs > 1`, the forked TransitFit workers once sat at 0% CPU
  for 20 to 35 minutes right after "TransitFit is spawning n_procs", with no further
  log output. Starting Python with `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  OMP_NUM_THREADS=1` fixed it: the workers ran at about 100% CPU 90 seconds later. The
  cause (BLAS threads plus fork) is assumed, not isolated; on macOS arm64 with numpy 2.4 (Accelerate) no run of 2026-12-20 hung without the
  variables. Since 0.35 (ADR 0044) Firefly sets the four BLAS variables to 1 for its workers (and limits a forked worker with
  `threadpoolctl`), so the user does not; this is protective, not shown to be needed.
- **Tests that spawn workers and a code tree put on `sys.path` by a relative path:** the spawned workers (macOS) import
  whatever `firefly` the interpreter's editable install points at, which may be another worktree. Unpickling then fails
  in every worker (`ModuleNotFoundError`), the pool loses its tasks and `Pool.map` waits for ever with idle workers
  (seen 2026-12-14 on `test_transitfit_fits_injected_visits_each_with_its_own_coefficients`: 3.5 hours, 0% CPU). Insert
  the code folder by **absolute** path, and run a test with `-o faulthandler_timeout=<seconds>` to see where it waits.
- **`__main__` guard with `nprocs > 1` (not needed since 0.35):** on macOS (spawn) the workers used to re-import the
  calling script, so a driver without `if __name__ == '__main__':` ran the whole pipeline again in every worker and ended in `WorkerDied`
  (both workers exit with code 1, "bootstrapping phase" in the worker logs). Firefly's pools now leave that import out (ADR 0044). It is
  still needed when the script defines its own detrending model (Firefly then keeps the import), and **in a test that starts a pool of
  its own** (`multiprocessing.Pool` outside Firefly's `PoolProxy`): keep the guard in every driver, as before.
- **MAST outages:** MAST returned HTTP 500 for a while on 2026-12-06 and killed several
  runs at the search step. The query is now retried five times (`TessMission._query`);
  a longer outage still fails, with the real error in `firefly_runs/Exception/`.

## Test runs

- **One run proves little for a shallow planet.** Before 0.52.0 HD 3167 b was reported at a/R\* 2.5 to 4.8 from one posterior: TransitFit's `Best` is the sample of highest likelihood, which leaves the prior out (ADR 0063). A run now reports the weighted median (`posterior.csv`, ADR 0065); TransitFit's tables and the verdict still hold `Best`, so **compare runs by `posterior.csv`**.
  Repeat a run before concluding, and read the per-curve levels,
  b against 1 + Rp/R\* and chi-squared per point (`validation/scoreboard/norm_arms.py`).
- **Cap the curves of a test run at about one batch for each process** (owner, 2026-12-22): `curve_sample` for 32 curves with a fixed `seed`, the same curves in every arm, when two settings are compared or a feature is shown to work. Batches run side by side, so fewer than `nprocs` of them save nothing. Not for shallow planets, which need every transit, nor for a
  last check against published values: a capped fit's wider errors hide a small bias.
- **Long fits run from a frozen snapshot** (`git worktree add --detach ~/DEV/firefly-snap-<name> <sha>`, the run script
  asserting `firefly.__file__` and `__version__`), one fit at a time, so that editing the package while they run changes
  nothing (workers import whatever `firefly` is on `sys.path`). Do not edit the package while a dry run or a test that
  reads the working tree is running. Scheduled follow-ups read the results after the run (the machine sleeps with the lid
  closed even under Amphetamine: compare CPU time with wall time).
