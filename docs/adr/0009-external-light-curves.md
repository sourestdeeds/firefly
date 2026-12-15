# 0009: Fit light curves the user supplies

- Status: Accepted
- Date: 2026-12-07

## Feature
`firefly(..., external_curves=...)` fits reduced light curves from any source (ground
telescopes such as SPEARNET's, HST, other space telescopes) as more TransitFit
filters, alone or with TESS and JWST. Firefly does the bookkeeping: it reads the
file, checks the time system, writes one curve per epoch, normalises, registers the
filters and gives each curve its detrending. The user supplies the measurements and a
short description. This was step 1 of the HST plan (done since: ADRs 0011, 0012, 0032) and is the route to
SPEARNET data. Where that data is (checked 2026-12-07; from the roadmap of 2026-12-06, removed 2026-12-15): HAT-P-26 b,
A-thano et al. AJ 166, 223 (doi 10.3847/1538-3881/acfeea), Table 4, "the detrended and normalised photometry using
the telescopes within SPEARNET", is a file on the journal site,
`content.cld.iop.org/journals/1538-3881/166/6/223/revision1/ajacfeeat4_mrt.txt`: a fixed-width CDS table of 30,751
rows (epoch, filter, BJD (TDB), normalised flux and error), already detrended and in BJD_TDB. For WASP-43 b
(arXiv:2604.05907) and WASP-11 b (arXiv:2604.05570) the tables are "in the online journal" and their file names are
not known. The TransitFit paper's WASP-127 b curves are "at the CDS"; its `vizier.submit` link returned errors on
2026-12-06, but the data were found later as VizieR catalogue J/MNRAS/527/4936 (downloaded 2026-12-11; they are the
fixtures of `tests/test_wasp127b.py`, see `tests/fixtures/README.md`). HST, TESS and JWST data in
all these papers come from MAST (DOIs 10.17909/T97P46, 10.17909/t9-nmc8-f686 and 10.17909/pmhe-db52 are cited as the
observation catalogues; Iraclis spectra "from Exo.MAST"). Not public, as far as the papers say: some HAT-P-26 b
transit times whose "raw light curves have yet to be published", and MuSCAT2 data supplied by a collaborator. The
journal file URL contains a revision number, so a fetcher by planet name would be fragile; the route taken is a reader
for the format and a description, with the user pointing at the file. **Principle behind it** (the roadmap of
2026-12-06): Firefly stays automatic where a source has a public archive (the user names a planet), and the
bring-your-own route still does the conversions itself (time system, normalisation, filter and telescope
bookkeeping), so the user supplies measurements and a short description, not preprocessing.

## Scientific basis
- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139) (SPEARNET): TransitFit
  fits multi-telescope, multi-filter data with per-curve detrending; ground-based
  SPEARNET photometry is the paper's own case.
- A-thano et al., AJ 166, 223 (doi 10.3847/1538-3881/acfeea, arXiv:2303.03610): publishes
  the HAT-P-26 b SPEARNET photometry as a machine-readable table, the reader's test
  data and the validation target. Its values were read through a summarising tool.
- Combining ground data, TESS and JWST in one run with one ephemeris is Firefly's own
  extension; the WASP-43 b paper (arXiv:2604.05907) fitted its datasets separately.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| A new `ExternalMission`, registered last in `MISSIONS` | TESS and JWST keep their filter indices and fetch order | Branches in the pipeline |
| `external_curves` is a list of dicts or the path of a JSON file; relative paths in the JSON are relative to it | No new dependency, and a filter map needs nesting | YAML, or a CSV manifest |
| `'external'` must be named in `mission` whenever `external_curves` is given, and the reverse; either mismatch stops the run | Adding it for the user would silently switch a TESS run to the multi-mission pipeline: different detrending limits, error scaling, and no summary row | Adding it automatically |
| `time_system` is required and only `'BJD_TDB'` is accepted; an optional `time_offset` is added to the times, and times that are then not Julian dates (2.3e6 to 2.5e6) are refused | Never infer the system from the numbers. UTC against TDB is about 69 s, more than the timing scatter on WASP-43 b. TransitFit's own conversion needs the observatory's position and cannot be checked against published times here. Tables often give BJD minus a constant and still call it BJD | Guessing; converting untested systems |
| A filter is `[low, high]` in nm or a profile `{'profile': path, 'unit': ...}`; the unit is required and a profile in another unit is rewritten in nm | TransitFit reads every profile as nm. An optical profile in angstrom read as nm gives about 4,700 nm, which looks plausible, so no range check can catch it | A default unit; built-in band edges (each would need a source) |
| Files with an epoch column become one curve per (filter, epoch) with no re-splitting; others are cut as TESS curves are | Already cut around each transit | Splitting everything |
| The telescope index is not exposed: the data file keeps writing 0 | TransitFit uses it as an array dimension and label; nothing found depends on it, and an untested field is worse than none | A `telescope` field |
| Pre-detrended curves use TransitFit's `['off']` model, which the mission adds after the run's list with its own limits entry; a run with no such curves passes TransitFit exactly what it did before | The limits pair with the models by position, so `['off']` needs one. A small TransitFit run confirms `['off']` gives no coefficients for that curve and still normalises it. This is the groundwork for HST's detrending | Detrending twice |
| The file's own epoch number is kept in the curve's record, while TransitFit's epoch index stays 0 to n-1 | Simultaneous observations in different filters share an epoch (epochs 596 and 685 of the HAT-P-26 b table do), which the TTV work will need | Reusing the file's number |
| Warn when a supplied curve's span does not contain the nearest predicted transit | Catches a wrong epoch, a leftover offset or a stale ephemeris | Silence |
| `ldtk_uncertainty_multiplier` defaults to 10 only when JWST is in the fit; 1 otherwise | The paper inflates it for JWST and HST. For HST curves the user passes 10 (said in the docstring and README) | 10 for every multi-mission fit | **[Erratum 2026-12-13: the paper used 10 for all five of its systems, ground and TESS included; see docs/literature-notes-2026-12-13.md.]**

## Expected behaviour
A missing file, a column that is not there, a time system other than `BJD_TDB`, a
filter value in the file with no band, a profile without a unit, duplicate names, or
no usable rows raises an error that names the entry. The run lists each curve with its
point count and scatter. TESS-only and JWST runs are unchanged (parity).

## Verification
- 121 tests. The reader on a trimmed copy of the real SPEARNET table (one in four
  rows of three groups, with the journal's header: `tests/fixtures/`); the entry checks;
  time offsets; JSON paths; profile units; the mission and curve pairing; the data
  file's detrending column; the placement warning; and a TransitFit run with an
  `['off']` model. Parity is unchanged apart from the list of known missions in the
  unknown-mission message, which it ignores with a positive check.
- Real data: the full HAT-P-26 b table (13 curves in 6 filters) was read. The
  HAT-P-26 b fit with `mission='external'`
  (2026-12-07, TransitFit 4.3.0, `seed=1`, `nlive=800`, primed Sloan and Cousins R and I
  profiles from upstream TransitFit at the pinned commit): no traceback; all six
  folded panels centred at phase 0; the 13 placement checks silent. Fitted P =
  4.234498 ± 3e-6 against the paper's linear ephemeris 4.234503 ± 1e-6. a/R\* 12.27 ±
  0.78 and i 89.3 ± 0.8 against the paper's 12.51 ± 0.07 and 87.82 ± 0.05 (0.3 and 1.8
  sigma of ours); ours are broad because the archive priors leave eccentricity free
  (0.12 ± 0.06) where the paper fixes it to 0. Per-band Rp/R\* against the paper's
  Table 8 (differences in our errors and the paper's combined): I -0.2, i' +0.2, r' -1.8,
  R -2.0, g' -2.4 and z' +2.7 sigma. **Four of six within 2 sigma; g' and z' are not,
  in opposite directions.** Jitter is not pinned at its 1e-2 limit (the largest, the
  z' curve of epoch 689, is 7.8e-3; several curves sit at the 1e-7 lower end, as they
  need none). This is a consistency check: the paper's fit combines these 13 curves
  with 16 literature ground, 50 HST and 3 TESS curves and fits per-epoch mid-times with
  P fixed, and has no SPEARNET-only result to compare with.
  **Addendum (2026-12-07, ADR 0010):** the same 13 curves fitted with `fitting_mode='all'`
  give P 4.2345012 ± 1.0e-6 (the paper: 4.234503 ± 1e-6) and per-band differences of g'
  -2.1, r' -1.6, i' +0.2, z' +1.6, R -1.2 and I -0.4 sigma, so all six bands are within about
  2 sigma. The folded fit above was not misaligned beyond its errors, but its period was
  less well constrained.
