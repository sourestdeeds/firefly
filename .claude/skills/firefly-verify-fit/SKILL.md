---
name: firefly-verify-fit
description: Use when running a Firefly fit, judging whether a fit is right, comparing results with published papers, citing literature values, or looking for the research already done (TransitFit, SPEARNET, JWST and HST papers). Covers the pass criteria for WASP-39 b, the limits of the JWST mode, where each paper was read, how to cite, and the traps that make a fit look fine when it is not.
---

# Verifying a Firefly fit against the literature

Moved here from CLAUDE.md so it loads only when a fit is run or checked. The rules that apply to every
session (never run fits from the repo root, an exit code of 0 proves nothing) stay in CLAUDE.md.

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

**What to read first in a finished fit** (the failures that look fine on the console, in the order they were found):
1. **The zip's `curve_levels.csv` and the warning of ADR 0034.** Curves whose fitted, detrended median is more than 5% from 1 mean a
   flat model: the fit found no transit. Check `b = a/R* cos i` against `1 + Rp/R*` (above it, the planet misses the star).
   Cause and the proposed fix: ADR 0040 (the normalisation constant's wide prior against TransitFit's flat-model penalty).
2. **The folded plot's chi-squared per point** (`validation/scoreboard/norm_arms.py` prints the rest): TESS-only fits have no
   jitter term, so 2 to 3 per point means the errors are too small and any significance is over-stated by that factor.
3. **Per-sector flux levels.** TESS sectors of one star can differ by 1 to 3% in median flux; `normalise_limits` is one pair for
   the whole retrieval, so a bound round the median of all curves excludes the true level of an outlying sector.
4. **Repeat before concluding, for a shallow planet.** The a/R*-inclination-b degeneracy has two modes that the sampler finds by chance
   (HD 3167 b: two runs of three at b 0.83, same code and settings); 55 Cnc e's geometry (a/R* 2.61 and i 73 against 3.52 and
   84.65) is still unexplained after the normalisation is fixed.
5. **The published yardstick.** `~/DEV/firefly-runs/scoreboard/ps_all.csv` holds every published row of the NASA table (median and
   1.4826 x the MAD as the spread; a spread of 0 happens when most rows are one number: use half the range and say so; the range
   is the fairer test). Archive values are often one source: do not treat them as truth.

exoplanet.eu streams at about 7 KB/s. Without a cached `eu.csv.gz` the first archive
refresh waits for it, so test drivers set `firefly.archive.ARCHIVE_FIRST_TIMEOUT = 5`.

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
programme 1224 (above). Next steps are in
`docs/roadmap.md`.

## Where the research is, and how to get more

Read these before re-researching. Local first:
- **`docs/literature.md`: the index of every paper read** (arXiv ID checked against the API, what was read and how,
  what it gave, where it is recorded). Start here. Add a row, or update the paper's row, whenever you read something.
- `docs/jwst-fitting-research.md`: the literature check, a verdict per methodological
  choice, WASP-39 b reference values tagged by provenance, limitations and next steps.
- `docs/hst-support-notes.md`: what was learned about HST data on MAST.
- `docs/priors-in-the-literature.md`: how published fits choose priors (two passes, 23 papers). The TransitFit authors' own prior
  tables are in the Manchester thesis, Tables B.1 (WASP-127 b: inclination 20% of the value, t0 0.007 d, P 1e-3 P: Firefly's
  defaults) and C.1 (WASP-126 b, TESS: inclination 1%, a/R* 8%, circular).
- `validation/scoreboard/`: the tools that read and compare runs (see CLAUDE.md, Layout).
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
  TransitFit. Read for method only (2026-12-07); relevant to `docs/roadmap.md`
  item 2.1 (timing statistics and orbital decay). Its caveats: the authors favour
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
them. Do not quote literature values from memory. Record every paper you read in `docs/literature.md` (one row per paper,
updated in place) with the passages read and how: `raw` (read in the paper's own text), `agent` (an agent's report,
not re-read), `register` (a number from `docs/reference-values.csv`) or `id only` (the id and title checked, text not
opened). PDF text is extracted with `pypdf` in a throwaway virtualenv; arXiv HTML is the better source where it exists.

## Traps found the hard way (fits, data and processes)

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
  a longer outage still fails, with the real error in `firefly/Exception/`.
