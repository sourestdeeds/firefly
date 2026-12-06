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

**Where the data is: not settled.** The TransitFit paper says its raw curves are at
the CDS and gives a link under `vizier.submit`, which returned "page unavailable" on
2026-12-06; VizieR itself also returned errors that day, so this does not show that the
data is absent. The catalogue name `J/MNRAS/527/4936` was tried and returned 404, also
during that outage. To do: retry later, and ask the SPEARNET authors (the project owner
is one) where the reduced curves are and in what format. If a catalogue exists, a
`SpearnetMission` that fetches it makes ground-based data automatic.

## The order

### PR 1: small items (about a day)
- Seed the curve sampling (`future-work.md` item 1).
- Asymmetric errors in the summary tables (item 4).
- Runs only, no code: the two JWST-only fits, all instruments and all but PRISM (item 5),
  to learn whether PRISM caused the a/R* of 10.49.

### Spike: find the real formats (about a day, nothing merged)
The design of PR 2 depends on what the data looks like, so look first.
- Locate the SPEARNET curves, as above.
- In a separate environment, install Iraclis, read its licence, and reduce one WFC3 visit
  (WASP-43 b, programme 13467). Record the run time, disk use, the time definition of its
  output, and whether it records scan direction.
- Output: a short note in `docs/hst-support-notes.md`. If Iraclis cannot be used, say why
  and PR 4 does not happen.

### PR 2: external curves, including SPEARNET (estimate: 1 to 2 days, longer with ground data)
- A mission that reads a folder of curves plus a small manifest (path, telescope, filter,
  time system), and converts, normalises and registers everything itself.
- Shared infrastructure that PR 3 needs: a detrending index and limits per mission, and a
  telescope index per curve, written to the TransitFit data file.
- **Validate:** reproduce the TransitFit paper's WASP-127 b fit from SPEARNET data
  (values are in the paper, arXiv:2103.12139). Needs the data from the spike.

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
