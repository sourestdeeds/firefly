# Examples

The `examples` folder contains a script for each mission and type of fit. These are intended as a starting point, and can be copied and changed for other planets. The
beginning of each script describes what is fitted, what is downloaded, and how to recognise a good result.

They can be run from any directory:

```bash
python examples/01_tess.py
```

The output is saved to `~/firefly-examples/<name>/`. To use a different location, set the environment variable `FIREFLY_EXAMPLES`. All of the scripts download data, and so
require a network connection.

## Scripts

| Script | Description | Data | Time taken |
|---|---|---|---|
| `01_tess.py` | TESS, using a tenth of the lightcurves | TESS SPOC 120 s | Not timed |
| `02_tess_ttv.py` | Transit timing variations with TESS, and the O-C plots | TESS SPOC 120 s | Not timed |
| `03_jwst.py` | JWST | JWST white-light curves | Not timed |
| `04_tess_jwst_joint.py` | TESS and JWST together | Both of the above | Not timed |
| `05_external_ground.py` | Lightcurves provided by the user | A table of ground-based data | Not timed |
| `06_hst_wfc3.py` | HST, including the reduction of the data | HST WFC3 G141 | 20.8 minutes to reduce and 21.8 to fit |
| `07_every_mission.py` | TESS, JWST, HST and ground-based data together | All of the above | 167 minutes, but did not converge. With the eccentricity fixed, 78.6 minutes |
| `08_kepler.py` | Kepler, using a tenth of the lightcurves | Kepler long cadence | Not yet run |
| `09_cheops.py` | CHEOPS, which requires `dace-query` | CHEOPS lightcurves from DACE | Not yet run |
| `10_k2.py` | K2, which is experimental | K2 long cadence | Not yet run |
| `11_tess_queue.py` | Every planet in the TESS list, using a `Queue`. `11_tess_queue.py 3` fits only the first three | TESS SPOC 120 s | Not timed. Several weeks for all of them |
| `12_by_hand.py` | The stages of a TESS fit one at a time, without `firefly()` | TESS SPOC 120 s | 34 minutes, using 8 of the 138 transits |

Scripts 04 and 07 combine several missions in a single fit, which goes further than published work with TransitFit. This is explained in [fitting several missions](../docs/guide/joint-fits.md).

## Which to choose

- To fit a single planet, begin with 01 for TESS or 03 for JWST.
- To measure the time of each transit, use 02. This is only possible with TESS.
- To combine missions, use 04. Script 07 combines all of them, but read the notes at the beginning first.
- To fit a list of planets, use 11.
- For Kepler, CHEOPS or K2, use 08, 09 or 10.
- To run or change the stages of a fit yourself, use 12, which is explained in [running the stages by hand](../docs/guide/by-hand.md).
- For lightcurves you have reduced yourself, use 05. HST data should be fitted with 06 instead.

## Checking the result

Errors during a fit are saved rather than raised, so a script can finish without having produced a result. Save the output with
`python examples/01_tess.py 2>&1 | tee log.txt` and search it for `Traceback`. Then look at the folded plot in `firefly_runs/plots/folded/`, which should show the transit centred at
phase 0, with a flat baseline at 1 and no pattern in the residuals. Further checks are described in [checking a fit](../docs/checking-a-fit.md).

Unless they are given the same `seed`, each run will use different lightcurves. Even with the same `seed`, the results will differ slightly.

## Data and licence

Two files of ground-based data are included, both from the SPEARNET observations of HAT-P-26 b (A-thano et al., AJ 166, 223, doi 10.3847/1538-3881/acfeea,
arXiv:2303.03610, Table 4), which are published under CC BY 4.0. They are intended for testing the file format, and not for scientific use.

- `data/hatp26b_spearnet_sample.txt`, used by 05, contains every 4th row for three of the lightcurves.
- `data/hatp26b_spearnet_all_epochs_decimated.txt`, used by 07, contains every 8th row for all 13.
