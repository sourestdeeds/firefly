# 0002: Fix the bugs found during the rewrite

- Status: Accepted
- Date: 2026-12-06

## Feature
Fix the faults that were reproduced deliberately while porting (ADR 0001), so that
paths which crash or mislead today work or fail with a clear message.

## Scientific basis
No method changes: these are software faults, so no paper supports or opposes the
fixes. TTV fitting itself is TransitFit's (Hayes et al.,
[arXiv:2103.12139](https://arxiv.org/abs/2103.12139), SPEARNET; not re-read here).
Making `fit_ttv=True` run again does not validate its results.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| One test per fault, written to fail first | Shows each fault is real and stays fixed | Relying on parity, which expects the old behaviour |
| Raise a clear error where there is nothing sensible to do (no transits, unknown archive) | A fit of nothing is worse than stopping | Carrying on |
| Keep parity, listing each case expected to differ and why | Unlisted differences still fail | Dropping parity |
| Leave the science issues alone: all-instrument JWST fits and the joint-fit timing offset | They need their own ADRs and literature | Quick patches |
| Package metadata now says GPL-3.0, matching the `LICENSE` file | The file is the legal text; the author can still choose to change either | Keeping MIT in the metadata |

## Expected behaviour
- `fit_ttv=True`, `archive='spearnet'`, `archive='all'` and `oc_fold` run under pandas 3.
- JWST fits with no archive period uncertainty fix P instead of crashing.
- `priors(user=False)` loads the archives itself if needed.
- A run that fails early records the real error in `firefly/Exception/`.
- A TESS run with no transits, or whose density statistics fail, stops with that error.
- A missing OEC or exoplanets.org archive no longer stops a run.
- The `plot` argument reaches TransitFit unchanged.
- A planet with no TIC id gets `N/A` instead of a `KeyError` from `priors()`.
- A TESS-only run prints the real zip path, including the fitting-mode folder (it used
  to print a path that did not exist). Parity ignores that folder in the message.
- The MAST search is retried five times, as the downloads already were, because a
  server error stopped three real fits at the search step on 2026-12-06.
- A short-term O-C that cannot be computed (curves spread over years leave the periodogram
  no frequencies) prints why and is recorded as NaN in `spear_ttv.csv`, not 0.

## Code review of the O-C plots (2026-12-17, 0.30.2)
The two O-C functions had been carried over unchanged from the pre-rewrite code (`_plot.py`, checked in git history) and were never read closely.
Judgement calls, each with a test in `tests/test_review_round4.py` that fails without the change:
- **Sign.** `oc()` plotted fitted minus reference and `oc_fold()` the reverse. In TTV mode TransitFit fits one t0 per epoch, each near the same reference time shifted by the timing
  variation (the O-C of an epoch is its fitted t0 minus the reference), so the standard convention, observed minus calculated, is fitted minus reference; `oc_fold` now follows it and a late
  transit plots above zero. The statistics (reduced chi-squared, the periodogram, its false alarm probability) do not depend on the sign, so `spear_ttv.csv` is not affected.
  The SPEARNET papers' own convention was not checked.
- **Periodogram period.** `oc_fold` times are the elapsed whole periods times P, in days, so the periodogram's period is already in days; the plot drew and labelled P times that
  (90 d for a 30 d signal at P = 3). The returned period, the one in the table, was right. Now drawn and labelled in days.
- **`oc()`** subtracted the two errors instead of adding them in quadrature, standardised the O-C but not its errors, labelled the standardised values as minutes and left two stray figures open.
  It now adds the errors in quadrature and plots minutes. It is kept because the README lists it.
- Both functions close their figures (the TTV summary made four per planet).
- `append_summary` keeps one row per run (a re-fit of a planet adds a row, nothing is replaced), now in run order within a planet: the table is the history of the fits.
  Replacing the old row was considered and rejected: the validation campaigns re-run planets to measure scatter.

## Verification
`tests/test_bugfixes.py`, and parity with the differences listed in
`tests/parity/test_parity.py`. A real WASP-43 b TTV fit on the final code is in
`docs/wasp43b-report.md`; real spearnet-archive fits beyond that are not run.
