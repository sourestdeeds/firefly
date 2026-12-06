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
- A short-term O-C that cannot be computed (curves spread over years leave the periodogram
  no frequencies) prints why and is recorded as NaN in `spear_ttv.csv`, not 0.

## Verification
`tests/test_bugfixes.py`, and parity with the differences listed in
`tests/parity/test_parity.py`. A real WASP-43 b TTV fit on the final code is in
`docs/wasp43b-report.md`; real spearnet-archive fits beyond that are not run.
