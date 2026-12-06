# Roadmap: from TESS and JWST to HST, SPEARNET data and timing analysis

Planned 2026-12-06, after PR #18. It orders the work in `docs/future-work.md` and the
HST options in `docs/hst-support-notes.md` into pull requests. Nothing here is started.
Every effort figure is an estimate, not a measurement. Every PR needs its own ADR
before code, papers checked against the arXiv API, and a version bump under the rule
in `CLAUDE.md`.

**Principle:** Firefly stays an automatic tool. Where a source has a public archive
(MAST, VizieR) the user names a planet and Firefly fetches and reduces the data. A
bring-your-own route exists for data that has no archive, and it still does the
conversions itself (time system, normalisation, filter and telescope bookkeeping) so
the user supplies measurements and a short description, not preprocessing.

## Would "step 1" cover SPEARNET data?
Yes, if it is designed for ground-based data from the start and not as an "HST csv
option". SPEARNET curves differ from TESS and JWST in ways the design has to take on:

| Difference | What Firefly does today | Needed |
|---|---|---|
| Several telescopes | `write_data_paths` writes `Telescope` 0 for every curve | A telescope index per curve; TransitFit detrends per telescope |
| Real filter curves | `FilterSet.add` already takes a filter file path (TESS uses one) | Reuse the files in upstream's `filters/` where they fit, or take a user file |
| Time systems | TESS and JWST curves are BJD_TDB | Convert JD or HJD in UTC to BJD_TDB from the archive's RA and Dec. Read TransitFit's `time_conversions.py` first. UTC against TDB is about 69 s, larger than the per-epoch timing scatter measured on WASP-43 b. The system must come from metadata or be declared, never guessed from the numbers |
| Detrending | One list for every curve | A per-mission detrending index and limits (shared with HST, below) |

**Where the data is (checked 2026-12-07).** The SPEARNET papers say their light curves
are in machine-readable tables with the article, not in a repository:
- *HAT-P-26 b* (A-thano et al., AJ 166, 223, doi 10.3847/1538-3881/acfeea): Table 4,
  "the detrended and normalised photometry for HAT-P-26 b using the telescopes within
  SPEARNET", is a file on the journal site,
  `content.cld.iop.org/journals/1538-3881/166/6/223/revision1/ajacfeeat4_mrt.txt`. It was
  downloaded and read: a fixed-width CDS table, 30,751 rows, columns epoch, filter,
  BJD (TDB), normalised flux and its error. **Already detrended** (second-order
  polynomial in TransitFit) and in **BJD_TDB**, so no time conversion and, if fitted
  again, the detrending should be switched off.
- *WASP-43 b* (arXiv:2604.05907) and *WASP-11 b* (arXiv:2604.05570): the full tables
  (SPEARNET light curves, mid-times) are "available in a machine-readable format in the
  online journal". The article pages were not fetched, so the file names are not known.
- *TransitFit paper* (arXiv:2103.12139): raw WASP-127 b curves "at the CDS"; the
  `vizier.submit` link returned errors on 2026-12-06 and no catalogue was found.
- HST, TESS and JWST data in all these papers are from MAST (DOIs
  10.17909/T97P46, 10.17909/t9-nmc8-f686 and 10.17909/pmhe-db52 are cited as the
  observation catalogues); Iraclis spectra "from Exo.MAST".
- Not public as far as the papers say: some HAT-P-26 b transit times whose "raw light
  curves have yet to be published", and MuSCAT2 data supplied by a collaborator.
The journal file URLs contain a revision number, so a fetcher by planet name is fragile.
The cheaper route for PR 2 is the reader for that fixed-width format plus a manifest,
with the user pointing at the file.

## The order

### PR 1: small items (done: #20, version 0.11.0)
- Seed the curve sampling (`future-work.md` item 1).
- Asymmetric errors in the summary tables (item 4).
- Runs only, no code: the two JWST-only fits, all instruments and all but PRISM (item 5),
  to learn whether PRISM caused the a/R* of 10.49. **Result:** it did not; the cause was
  TransitFit's folded mode (ADR 0010, below).

### Spike: find the real formats (done 2026-12-07; nothing merged)
Results are in `docs/hst-support-notes.md` ("Spike results") and above. In short:
- SPEARNET curves exist as journal tables in a fixed-width CDS format (BJD_TDB,
  detrended). Their size and format are known for one paper.
- Iraclis reduces a WFC3 visit in 3.6 minutes on the current stack, gives BJD_TDB and
  the scan direction, and so PR 3 can take the direction from the data. But
  `pylightcurve` loads pickles from Dropbox and falls back to unverified TLS, and the
  licence is unclear, so PR 4 needs the contained route described there, and an answer
  from the Iraclis authors on the licence. PRs 2 and 3 are not affected.

### PR 2: external curves, including SPEARNET (done: #21, version 0.12.0)
- A mission that reads a folder of curves plus a small manifest (path, telescope, filter,
  time system), and converts, normalises and registers everything itself.
- Shared infrastructure that PR 3 needs: a detrending index and limits per mission, and a
  telescope index per curve, written to the TransitFit data file.
- **Validated** on the HAT-P-26 b SPEARNET table (13 curves, 6 filters; not WASP-127 b, whose
  data could not be found): P agrees with the paper's ephemeris, four of six bands within
  2 sigma of its Table 8 (g' and z' at -2.4 and +2.7), a/R\* and i consistent but broad
  because the archive priors leave eccentricity free. See ADR 0009.

### The fold-mode fix (found while validating PR 2; ADR 0010)
Fitting several JWST modes together gave a wrong a/R* because TransitFit's folded mode
folds one-visit filters with an unmeasured period. Firefly now fits those in `all` mode
and checks every folded run (`fold_alignment.csv`). The first real-data tests and
fixtures (`tests/test_real_data.py`) came with it. Open: a data-driven initial ephemeris.

### PR 3: HST systematics (estimate: 2 to 3 days plus validation)
- The model of the TransitFit paper, Sec. 3.4, Eq. 29: a ramp in each orbit, a visit-long
  trend and a scan-direction offset. Firefly implements it as a picklable callable (not a
  closure over module globals; upstream's `hst.py` uses globals). Test with `nprocs>1`
  under macOS spawn.
- Find visit starts and orbit breaks from time gaps, drop the first orbit of a visit and
  the first exposure of each orbit, and take the scan direction from the data when the
  reduction records it, not from upstream's alternation assumption.
- **Validate** on synthetic ramps injected into a known transit, then on the real visit
  from the spike. Check the Kreidberg et al. 2018 reference before citing it.

### PR 4: automatic HST from MAST (estimate: 1 to 2 weeks, only if the spike succeeds)
- `HstMission`: query MAST, download the raw frames, run Iraclis, hand the curves to the
  PR 3 model. This is the part that keeps Firefly automatic for HST.
- Heavy: gigabytes per visit and a long reduction. Needs a decision on the Iraclis
  dependency (licence listed as "Other", last updated November 2024).

### PR 5: TTV statistics, then PR 6: orbital decay (each about 2 to 4 days)
- PR 5 is `future-work.md` item 2: a fitted linear ephemeris with chi-squared and BIC,
  as A-thano et al. do.
- PR 6 is item 3: `fit_ttv_taylor` in TransitFit 4.3.0, with injected-signal tests
  (`inject_ttv_signal.py`).
- This is where the open question of one ephemeris across missions and years is decided
  (Firefly rejects `fit_ttv` for multi-mission fits; upstream's HST example uses
  `allow_ttv`).
- **The capstone:** A-thano et al. (arXiv:2604.05907) combined SPEARNET ground data, HST,
  TESS and JWST mid-times (188 of them) for WASP-43 b and tested for decay. PRs 2 to 6
  together would let Firefly reproduce that analysis from a planet name, which is the
  validation target for this order.

### Any time
- `error_scaling` for the TESS path (item 6): small to medium, independent.
- Lower priority items from `future-work.md` (item 7).

## Risks
- **Data access:** if SPEARNET data is only available through the collaboration, PR 2 still
  works for any user who has it, and cannot be automatic.
- **Iraclis:** a licence or build problem ends PR 4. PRs 2 and 3 still give HST support
  for reduced curves.
- **One ephemeris over a decade:** HST (2010s) with TESS and JWST in one fit may need
  per-visit times; this is decided in PR 6 and may reorder PR 3.
