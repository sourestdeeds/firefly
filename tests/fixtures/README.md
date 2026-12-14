# Real-data fixtures

Small samples of real data, kept so that tests can check Firefly against published
tables and values and not only against synthetic inputs. Each entry says where the data
came from, what was done to it, and which paper it is tied to.

**Two kinds of fixture.** Tests on the first kind check Firefly against data it did not
produce. Tests on the second kind are *regression checks*: the file came from an earlier
run of Firefly or TransitFit, so a test on it shows the code still reads it the same way,
not that the numbers are true.

## Independent data (not produced by Firefly)

| Path | What it is | Source | Tied to |
|---|---|---|---|
| `hatp26b_spearnet_sample.txt` | every 4th row of 3 (filter, epoch) groups | Table 4 of A-thano et al., AJ 166, 223 (doi 10.3847/1538-3881/acfeea, arXiv:2303.03610), the SPEARNET HAT-P-26 b photometry in the journal's machine-readable format. CC BY 4.0 (the version-of-record licence in Crossref, checked 2026-12-07). Rows unchanged apart from being subsampled | the `mrt` reader |
| `hatp26b_spearnet_all_epochs_decimated.txt` | every 8th row of all 13 (filter, epoch) groups, with the original header | same table | the paper's Table 2 (the 13 nights and filters) and its linear ephemeris (Eq. 3) |
| `wasp127b_spearnet/*.csv` | the six SPEARNET ground-based light curves of WASP-127 b (TNT i' and r', TRT-GAO R, PROMPT-8 R, TNT u' twice; 2017 to 2019). All rows of the four smaller files; every 10th row of the TNT i' night and every 30th of the TNT r' night; times, fluxes and errors written to 8 decimals; nothing else changed (columns `Time` BJD_TDB, `Flux` normalised, `e_Flux`, `Band`, `Inst`). | VizieR catalogue J/MNRAS/527/4936 (Hayes et al. 2024, MNRAS 527, 4936, arXiv:2103.12139; catalogue DOI 10.26093/cds/vizier/bg-gf-4t8), tables `tnti`, `trtgaor`, `promptr`, `tntr`, `tnt1u`, `tnt2u`, downloaded 2026-12-11 from the VizieR mirror vizier.idia.ac.za; catalogue contact A. Priyadarshi. **Terms:** the files' own header points to `cds.unistra.fr/vizier-org/licences_vizier.html`, which could not be opened on 2026-12-11; a web search summary of VizieR's rules of usage says the data are free for scientific use if the original authors and publication are cited (commercial use depends on the data's origin; this was not read from the rules page). Cite Hayes et al. 2024 and the catalogue wherever they are used. | the Chen et al. (2018) ephemeris and the paper's own fit, Table 3 of the paper (`docs/reference-values.csv`, `hayes_t3_*`) |
| `nasa_eccentricity_rows.csv` | seven rows of the NASA table: HAT-P-26 b (e 0.12 +- 0.06), HAT-P-17 b (0.35 +- 0.01), HAT-P-18 b (0.03, no error, flagged an upper limit), HD 93351 c and omi UMa b (asymmetric errors that give opposite verdicts depending on the side), TOI-3457 b (flagged -1), HIP 63242 b (0.23, no error, no flag) | NASA Exoplanet Archive composite table (`pscomppars`): the 36 columns Firefly caches on 2026-12-10, plus `pl_orbeccenerr2` and `pl_orbeccenlim` queried on 2026-12-11 (the eccentricities agree in all rows) | ADR 0020 and ADR 0024; the sign of the limit flag was checked on HAT-P-18 b, where Bonomo et al. (arXiv:1704.00373) print "< 0.087" (raw text) and NASA lists 0.087 with flag 1 |
| `eu_eccentricity_rows.csv` | three rows of the exoplanet.eu catalogue (HAT-P-26 b, GJ 436 b with asymmetric errors, HAT-P-17 b with no error), 16 columns, as the loader reads them | exoplanet.eu `catalog/csv`, as cached by Firefly on 2026-12-10 (`eccentricity_error_min` is the error toward zero) | ADR 0024 |
| `exoclock_planets_excerpt.json` | the entries of seven planets (HAT-P-26 b, HAT-P-17 b, HAT-P-18 b, GJ 436 b, TOI-640 b, WASP-43 b, TrES-2 b) as ExoClock publishes them, all 81 fields | ExoClock `planets_json` (https://www.exoclock.space/database/planets_json), fetched 2026-12-12; ExoClock states no licence (ADR 0025); the ephemeris is that of Kokori et al., arXiv:2511.14407 | ADR 0025 |
| `nasa_ephemeris_rows.csv` | four rows of the NASA table (GJ 436 b, TOI-640 b, WASP-43 b, TrES-2 b), the 36 columns Firefly caches plus `pl_orbeccenerr2` and `pl_orbeccenlim` | NASA Exoplanet Archive `pscomppars`, as cached on 2026-12-10 (the two added columns queried 2026-12-11) | ADR 0025 |
| `nasa_eccentricity_rows.csv` | the rows of HAT-P-26 b (e 0.12 +- 0.06), HAT-P-17 b (0.35 +- 0.01) and HAT-P-18 b (0.03, no error) | NASA Exoplanet Archive composite table (`pscomppars`), as cached by Firefly on 2026-12-07, rows unchanged; the archive's terms of use were not checked | the eccentricity rule (ADR 0020); the HAT-P-26 b values are those of Hartman et al. (arXiv:1010.1008, `hart_ecc` in the register) with the omega of Knutson et al. (arXiv:1312.2954, `knut_w`) |
| `nasa_inclination_rows.csv` | `pl_orbincl` and `pl_orbinclerr1` of the 14 scoreboard planets (ADR 0023) and one planet (Kepler-257 d) with no stated error | NASA Exoplanet Archive composite table (`pscomppars`), as cached by Firefly on 2026-12-12, rows unchanged; the archive's terms of use were not checked | the inclination prior width (ADR 0026) |
| `jwst_whtlt/*.ecsv` | 48 integrations from the middle of five real JWST stage 3 white-light products: `niriss` (one column per spectral order), `miri` and `nircam` (one column), `g235h` (two detectors, both good), `g395h_nrs1_unusable` (NRS1 flux unusable: programme 1366, observation 3) | `_whtlt.ecsv` files from MAST, trimmed with astropy and rewritten as ECSV (so the header is astropy's, the values are MAST's) | `firefly.missions.jwst._read_whtlt` and `jwst_whitelight` |

## Earlier Firefly or TransitFit output (regression checks)

| Path | What it is | Source | Tied to |
|---|---|---|---|
| `archives/{nasa,eu,oec,org,kep}.csv.gz` | small samples of the five archive tables, written for the old parity tests by `tests/parity/make_fixtures.py` (removed on 2026-12-13; it is in git history, the commit before this one) | the archives as cached when they were made; not independent of Firefly's own reading of them | `tests/test_bugfixes.py` (a regression check that the loaders still read them) |
| `wasp39b_jwst/*.csv` | two white-light curves (NIRISS/SOSS, NIRSpec G235H), 537 and 727 points | public JWST products from MAST **as read and normalised by Firefly** (`Time` BJD_TDB, `Flux`, `Flux err`) | the JWST mission and the multi-visit fit (ADR 0010) |
| `wasp43b_tess/transit_*.csv` and `expected_tmid.csv` | four single-transit TESS 120 s SPOC curves **cut by Firefly**, and the mid-times TransitFit 4.3.0 fitted to them | public TESS data from MAST; the mid-times are from our own `fit_ttv=True` run of 2026-12-06 (reference-epoch t0 plus epoch number times the fixed period 0.8134742296) | the linear ephemeris of A-thano et al., arXiv:2604.05907 (Eq. 3: T0 2457423.44976, P 0.81347406) |
| `transitfit_output/<run>/output_parameters/` | real TransitFit 4.3.0 result files (`Complete_results.csv`, `results_with_asymmetric_errors.csv`, `filter_N_summary.csv`) of five runs of 2026-12-06 | our own runs; the folder name says which | the result readers and the fold-alignment check (ADRs 0008 and 0010) |
| `wfc3_visit/wasp43b_iccz30_white.csv` | the white-light curve of one WFC3 G141 transit visit, with each exposure's scan direction | public HST programme 13467 raw frames from MAST **reduced with Iraclis 1.5.4** (extraction only, network blocked); columns `Time` BJD_TDB, `Flux` e-, `Flux_err`, `ScanDirection` | the HST systematics model of Hayes et al., arXiv:2103.12139, Sec. 3.4 (Eq. 29) |
| `wfc3_fit/firefly/WASP-43 b/` | `summary_output.csv` and the three `fitted_lightcurves` csv of the real fit of the three WFC3 visits (nlive 800, folded) | our own Firefly and TransitFit 4.3.0 run of 2026-12-07 from the curves reduced by `reduce_hst` | the density plot's model line (ADR 0012); a regression check only |
| `hatp26b_all_missions/t0_f<filter>_e<epoch>.csv` | the 19 input curves of the real all-missions fit of HAT-P-26 b (ADR 0014), as Firefly gave them to TransitFit (split and normalised, not detrended; TESS filter 0, NIRISS 1, six ground filters 2 to 7, the two WFC3 visits 8): Time (BJD_TDB), Flux, Flux_err | our own Firefly run of 2026-12-07 (example 08), from TESS, JWST, the SPEARNET ground data (every 8th row) and HST | the data ephemeris (ADR 0015); curves of a fit that did not converge, a regression check and not independent data |
| `folded_runs/<run>/` | `output_parameters/summary_output.csv` and the folded, detrended `fitted_lightcurves` of two real folded fits: `hatp26b_all_missions` (the one that did not converge) and `wasp39b_tess_niriss` (TESS sectors 51 and 91 with the NIRISS visit; our own run of 2026-12-06) | our own Firefly and TransitFit 4.3.0 runs | the folded-curve shifts of `check_fold` (ADR 0015) |
| `wfc3_visit/wasp43b_iccz30_headers.csv` | `EXPSTART`, `EXPEND`, `EXPTIME`, `RA_TARG` and `DEC_TARG` of the 75 raw exposures of the visit above | the FITS headers of the MAST raw frames, 2026-12-07 | the check of Iraclis's BJD_TDB against astropy (ADR 0012, roadmap 1.2a): independent of Iraclis |
| `wasp39b_inputs/{tess,niriss}_e<n>.csv` | the 9 input curves (TESS sectors 51 and 91, and the NIRISS visit) of the WASP-39 b joint fit, as Firefly gave them to TransitFit | our own Firefly run of 2026-12-06, from MAST | the timing audit (`validation/timing_audit.py`); regression only |
| `folded_runs/*/plots/posteriors/folded/batch_*_samples_results_with_asymmetric_errors.csv` | the results of each batch of the folded stage of the two real folded fits above | our own runs | the batch-consistency check (roadmap action 2): the all-missions fit has two batches that disagree |
| `mast_13467_g141.csv` | the MAST metadata of every G141 exposure of HST programme 13467 (6421 rows, 52 visits, several targets, with the level-2 `hst_` composites): obs_id, target, filter, `t_min` and `t_max` in MJD (UTC) | `astroquery.mast.Observations.query_criteria(proposal_id='13467', instrument_name='WFC3/IR')`, 2026-12-07, columns trimmed | the visit selection of ADR 0012 (a regression pin on what MAST listed that day, not a published table) |

The Iraclis output was not compared with a published light curve, so the tests on it check
the properties the paper describes (four orbits, the ramp in each, the scan-direction
offset), not Iraclis's numbers. The licence of Iraclis is unresolved (a Creative Commons
file next to a GPL classifier; see `docs/hst-support-notes.md`); the HST frames themselves
are public, and this file is a derived light curve.

### `wasp127b_spearnet/` in more detail
Row counts in the catalogue against Table 1 of the paper: TNT i' 29,062 (paper 24,720), TRT-GAO R 1,236 (1,223),
PROMPT-8 R 402 (413), TNT r' 68,769 (68,480), TNT u' 736 (741) and 1,527 (1,531). The reason for the differences was
not found. The flux is normalised in the catalogue (the paper's Table 2 prints unnormalised values). The two partial
transits (PROMPT-8, egress only; TNT u', ingress only) are kept on purpose: `tests/test_wasp127b.py` checks that Firefly
refuses to time them. Rebuild with `~/DEV/firefly-runs/vizier_4936/make_fixtures.py` from the six VizieR tables.
**Power of the test on it:** our mid-time errors are 50 to 136 s against the published ephemeris' 9 to 17 s, so it can
only catch timing errors of a few minutes (the check used: 3 sigma and 5 minutes). It is independent data, a planet
without known timing variations, and not one Firefly was tuned on.
