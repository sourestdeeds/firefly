# Examples

`examples/` in the repository has one script for each mode and mission: TESS, TESS with timing variations, JWST, TESS and JWST together, your own
ground curves, HST WFC3, Kepler, CHEOPS and K2, and every kind of data in one fit. Each script is one call to `firefly()`, and its docstring says
what it fits, what it downloads, where its output goes and what a good result looks like.

Run them from anywhere:

```bash
python examples/01_tess.py
```

They work in `~/firefly-examples/<name>/` (set `FIREFLY_EXAMPLES` to change the root) and refuse a directory inside the repository, because
`firefly()` writes everything to `./firefly/` in the current directory. Each script sets the BLAS threads to 1 first and wraps its run in
`if __name__ == '__main__':`; since 0.35 neither is needed by Firefly ([install](install.md)), and both are kept so that the scripts also run with
an older version. All but the last need the network.

| Script | Mode | Data | Output | Measured run time |
|---|---|---|---|---|
| `01_tess.py` | `mission='tess'`, a tenth of the curves | TESS SPOC 120 s | `firefly/folded/*.zip` | not timed |
| `02_tess_ttv.py` | `fit_ttv=True`, then `oc`, `oc_fold` | TESS SPOC 120 s | `firefly/ttv/folded/*.zip` | not timed |
| `03_jwst.py` | `mission='jwst'` | JWST white-light curves | `firefly/*.zip` | not timed |
| `04_tess_jwst_joint.py` | `mission=['tess', 'jwst']` (Firefly's own extension for TransitFit; Carter et al., arXiv:2407.13893, did a joint fit with another code) | both | `firefly/*.zip` | not timed |
| `05_external_ground.py` | `mission='external'` | a ground-based table | `firefly/*.zip` | not timed |
| `06_hst_wfc3.py` | `mission='hst'` (finds, reduces and caches the visits itself) | HST WFC3/IR G141 | `firefly/*.zip` | 20.8 min to reduce, 21.8 min to fit |
| `07_every_mission.py` | `mission=['tess', 'jwst', 'external']` with HST visits and ground curves in the external entries (Firefly's own extension, ADR 0014) | TESS, JWST, HST WFC3, ground | `firefly/*.zip` | 167 min for the first full run, which did not converge; the same with eccentricity fixed and 0.17 converged in 78.6 min (one run); this script as shipped, eccentricity free, is not yet run (read its docstring) |
| `08_kepler.py` | `mission='kepler'`, a tenth of the curves (ADR 0028) | Kepler PDCSAP long cadence | `firefly/*.zip` | not run yet |
| `09_cheops.py` | `mission='cheops'` (needs `dace-query`) | CHEOPS DRP light curves from DACE | `firefly/*.zip` | not run yet |
| `10_k2.py` | `mission='k2'`, experimental (ADR 0028) | K2 PDCSAP long cadence | `firefly/*.zip` | not run yet |

## Checking a run

`firefly()` catches exceptions and archives them, so an exit code of 0 proves nothing. Look for `Traceback` in the output
(`python examples/01_tess.py 2>&1 | tee log.txt`), open the folded plot in `firefly/plots/folded/` (the transit centred at phase 0, a flat baseline at 1,
residuals with no structure) and read the results in the zip's `output_parameters/`. Fits are not seeded unless `seed` is passed, so two runs differ by
the sampling noise. [Checking a fit](checking-a-fit.md) goes through what else to read.

## Which one

- **One mission, a good dataset:** 01 for TESS, 03 for JWST.
- **A mid-time for each transit:** 02. It is TESS only, because `fit_ttv` is refused with other
  missions.
- **Both missions in one fit:** 04. **Every kind of data in one fit** (TESS, JWST, HST, ground): 07. Read the docstrings first.
- **Kepler, CHEOPS or K2:** 08, 09 and 10 (K2 is experimental, see ADR 0028).
- **Data you reduced yourself:** 05 for the file format, 06 for HST, whose visits need the scan
  direction and a visit number and are fitted on their own.

## Data and licence

`data/hatp26b_spearnet_sample.txt` (used by 05) is every 4th row of three (filter, epoch) groups, and
`data/hatp26b_spearnet_all_epochs_decimated.txt` (07) every 8th row of all 13 groups, of Table 4 of
A-thano et al., AJ 166, 223 (doi 10.3847/1538-3881/acfeea, arXiv:2303.03610), the SPEARNET HAT-P-26 b
photometry in the journal's machine-readable format, **CC BY 4.0** (the same files as
`tests/fixtures/`). It is for trying the file format, not for science.

The other pages that go with the examples are [the HST notes](hst-support-notes.md), [the WASP-43 b report](wasp43b-report.md) and
[the design decisions](design-decisions.md).
