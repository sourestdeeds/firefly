# Parity tests

Old (`legacy/firefly_legacy.tar.gz`) and new (`firefly`) code are run on the same cases and
everything they produce is compared. TransitFit, MAST and downloads are faked, so no
fits run and no network is needed.

    .venv/bin/python -I -m pytest -n 6 <repo>/tests/parity

`selftest.py` shows the harness is deterministic and `mutants.py` that it catches
deliberate changes. Run both after changing the driver or the comparison.

Output is left in `~/DEV/firefly-runs/parity/<case>/{a,b}` (a = legacy).

Coverage of the old code (what parity can and cannot vouch for):

    FIREFLY_PARITY_COVERAGE=1 <pytest as above>
    cd ~/DEV/firefly-runs/parity
    printf '[paths]\nlegacy =\n    <repo>/legacy/firefly_legacy/\n    */pkg/firefly/\n' > rc
    coverage combine --rcfile=rc --data-file=coverage coverage.*
    coverage report --rcfile=rc --data-file=coverage -m

Cases ending `_pandas2` restore three old pandas behaviours, because `fit_ttv=True`
and `oc_fold` fail under pandas 3 before reaching the code behind them.

## History

Before the old interface was removed, 58 old-versus-new cases passed, including ones
that reached internals (archive refresh and fallbacks, white-light layouts, helper
functions). Only public-interface cases can be compared now; those internals have
direct tests in `tests/test_units.py`.

## Not verified by parity

| What | Why |
|---|---|
| Real TransitFit, MAST and archive servers | Faked by design |
| `gen_tess(archive='eu' or 'nasa_full')` | No fixture with the needed columns |
| `tic = 'N/A'` in the priors | Apparently unreachable, not proven |
| Failures of the copy or `rmtree` steps in post-processing | No case forces them |
| TESS products that are all removed by the cadence and `_dvt` filters | No case |
| Edge branches of `read_fitted_lc` (no transit points, transit at the edge, masked too much) | No case |
| Real TTV and SPEARNET fits | They run now, but their results have not been checked |

## Removed on purpose

The old module names (`_archive`, `_utils`, `_jwst`, `_plot`) and their function
wrappers; `discover`, `plot_epoch`, `mw`, `lc_plot`, `plot_coupled_comparison`,
`plot_ld_params`, `spearnet_archive_ld_params`, `clip`, `_alias`, `_nasa_full`,
`suppress_print`, `NaNError`; the `lightkurve` and `pyastronomy` dependencies.
`PriorBuilder` also no longer reads five SPEARNET error columns it never used.

## Changed on purpose

Archive refresh (ADRs 0024 and 0025, pending the parity run): exoplanets.org is no longer refreshed with the other archives and
ExoClock is, so a case that records the downloads sees `exoclock` where it saw `org`; `archive='org'` and `'all'` download
exoplanets.org on demand. The NASA download gains two columns (`pl_orbeccenerr2`, `pl_orbeccenlim`) and the exoplanet.eu
table one. ExoClock's ephemeris is the default for the NASA archive (ADR 0025), but parity fakes every server and its
fixtures hold no ExoClock table, so the NASA values are used and the numbers are unchanged.

Folded fits (ADR 0022, version 0.22.1): the TransitFit fork combines the filters' P and t0 together and
reports the same values, where the pinned upstream averaged them separately. This changes the TESS-only
folded path as well (WASP-39 b TESS: a/R\* and inclination within their run-to-run scatter, the period
scatter between identical runs from 0.87 to 0.45 of its error). Parity runs fake TransitFit, so no case
here can see it; the evidence is the real runs in ADR 0022.

The density figures, and the `Binned Sigma`, `Binned Sensitivity` and `Binned Observation
Sensitivity` columns of the summary table, differ from the old code since ADR 0013 (a fixed
10 minute bin, a fine model line, colours by epoch for small fits) and are left out of the
comparison on both sides. A test checks the figures and the column are still written.

Console wording (ADR 0018): the messages Firefly prints for the archives, the closest-name match, the priors
table, the MAST results, the quality mask, the epoch split, the curve counts and the ephemeris priors were
reworded. `console_forms.py` reduces **both** sides' stdout to the facts those messages carry, and every other
line is still compared as it is. A fact only the new wording has (the total of cadences, the host radius, the
number of points) is dropped from the new side, never added to the old. The two plan lines (`Passing all the
data to TransitFit.` and the new one) are dropped on both sides, because the legacy multi-mission path never
printed one. `tests/test_parity_console.py` checks every family against the package's own formatters, so a
change of wording fails there; `mutants.py` has two mutants of printed numbers that must still be caught.

## Bugs fixed after the rewrite

See `docs/adr/0002`. `tests/test_bugfixes.py` covers them, and `test_parity.py` lists
the cases that now differ from the old code, with the reason. A listed case that
matches again fails the test. The one fix that touches every TESS run (`plot` is no
longer replaced by `None`) is normalised there instead, so those cases stay compared.

Cases ending `_pandas2` restore old pandas behaviours so that the legacy code gets
past its own crashes.

## Still open

- `mission='jwst'` with every instrument can give a wrong answer without an error.
- The joint TESS+JWST fit leaves a timing offset of about 45 s on NIRISS (also seen
  with TransitFit 3.4.1).
- The SPEARNET transit duration estimate is given a radius ratio where it expects a
  radius in Jupiter radii (unchanged, effect not checked).
