# What TransitFit 4.3.0 adds over 3.4.1, and what Firefly could use

Written 2026-12-06 so that new Firefly features can start from what the pinned
TransitFit already offers. Firefly pins `6bb8ce9` (4.3.0), which is the head of
upstream `master`. The other upstream branches are older or behind it.

**How this was made.** The `run_retrieval` signatures and the module lists of the PyPI
3.4.1 wheel and the pinned commit were compared by script. The upstream commit log and
the description of upstream pull request 9 were read. The new modules' docstrings and
signatures were read; none of the new options was run through Firefly. The pull
request text is the authors' statement of what they fixed and is not independently
re-checked here. **No paper describing the changes since 3.4.1 was found** (arXiv
searched 2026-12-06; the only TransitFit methods paper is Hayes et al.,
arXiv:2103.12139, MNRAS 527, 4936, 2024), so a feature built on them should cite the
code and commit, and say so.

## `run_retrieval`: what changed
New arguments (all keyword, none removed, no default changed):

| Argument | Default | What it does (from its docstring or code) |
|---|---|---|
| `fit_ttv_taylor` | False | Fits TTVs with a Taylor expansion of the ephemeris: a period derivative and second derivative (`p_prime`, `p_dprime`), i.e. orbital decay or a quadratic ephemeris, instead of one t0 per epoch |
| `use_differential_evolution` | False | Differential evolution (new `de.py`) instead of dynesty. Has a memory-monitoring callback |
| `use_ultranest` | False | UltraNest sampler instead of dynesty; output converted to a Results object |
| `weighted_uncertainties` | True | Weighted or unweighted combination of the uncertainties from batches |
| `ld_fit_method` `'exoctk'`, `'exotik'` | | New limb-darkening handlers (`exoctk_handler.py`, `exotik_handler.py`). They fail to import here (`pkg_resources`), so unusable until fixed |

New modules: `ttv_fitting.py`, `find_ttv_priors.py`, `inject_ttv_signal.py`
(inject a synthetic TTV signal into light curves, for testing), `count_params.py`,
`new_error_analysis.py`, `de.py`.

## Behaviour changes that already affect Firefly
From upstream pull request 9 (2026-11-27 to 12-01), which has 18 regression tests that
the authors say fail on the old code:
- **The likelihood was off by a factor of 2** (-chi2, now -chi2/2). Fitted uncertainties
  are about 1.4 times larger than 3.4.1's. Do not compare uncertainties across versions.
- **`allow_ttv` now has one t0 per epoch.** Before, there was one per light curve, with
  dead dimensions averaged into the reported t0. This is the mode behind Firefly's
  `fit_ttv`, so TTV results from 3.4.1 are not comparable.
- **Taylor TTV mode** wrote every curve's ephemeris into shared arrays, so it was
  effectively linear; fixed. Fixed `p_prime`/`p_dprime` priors were ignored; fixed.
- **Asymmetric errors:** `results_with_asymmetric_errors.csv` is now written in folded
  mode, and the weights were wrong before. Firefly reads only the symmetric `Error`.
- **Error scaling (`escale`) has a log-uniform prior** (commit 2025-08-16). Firefly's
  limits for it are set for that.
- Smaller: filter-profile unit handling, uniform limb-darkening priors, the
  detrending reference time (no longer jumps by P), NaN handling in weighted
  averages, `LightCurve.fold` actually folds, LDTk initialised once and the dynesty
  pool closed after each batch.

## What Firefly could use, in order of value
1. **Orbital decay or a period derivative (`fit_ttv_taylor`).** The SPEARNET WASP-43 b
   paper (arXiv:2604.05907) tests for orbital decay with an orbital-decay model and
   reports dP/dE = -3 +1/-1 x 10^-11 d per orbit and no strong evidence of decay. Firefly's
   TTV mode gives per-epoch times and an O-C periodogram but no decay fit, so this would
   let it reproduce that test. Needs an ADR; first read how the priors file and the
   `p_prime` parameters are set up (`ttv_fitting.py`, `count_params.py`, the docstring of
   `run_retrieval`), and check the TransitFit repo's demo.
2. **Asymmetric errors.** Already written in folded mode. Reporting them in the summary
   tables is a small change that matters for skewed posteriors such as a/R* and i.
3. **`weighted_uncertainties`.** Expose it, with the default unchanged. Needs a check of
   what it does to a batched TESS fit before deciding a default.
4. **UltraNest and differential evolution.** UltraNest is a second nested sampler, which
   would give an independent check on a failed or doubtful dynesty run (as with the
   WASP-43 b TESS fit), but it is not a Firefly dependency and its settings differ. No
   evidence yet that either beats dynesty here.
5. **TTV injection (`inject_ttv_signal.py`).** A way to test Firefly's TTV path against a
   known signal. Useful for a test, not a user feature.
6. **`exoctk` / `exotik` limb darkening.** Blocked by the import failure upstream.

## Not examined
Whether the `p_prime` workflow needs data from several epochs per curve; how
UltraNest or DE behave on Firefly's priors; any run of the new options.
