# 0032: HST as a mission

- Status: Accepted 2026-12-14 (0.25.0, breaking: an external entry with `systematics` is refused; `reduce_hst` returns a folder)
- Date: 2026-12-13

## Feature
`firefly('wasp43b', mission='hst')` finds the planet's WFC3/IR G141 transit visits on MAST, reduces them with Iraclis
(a dependency since ADR 0012's revision of 2026-12-13), and fits them with the WFC3 spatial-scan model of ADR 0011,
alone or beside any other mission (`mission=['tess', 'jwst', 'hst']`). Until now HST was a two-step route through the
external-curves mission: `reduce_hst(...)` wrote a json with `systematics: 'wfc3'` and the user passed it to
`firefly(mission='external', external_curves=path)`. HST is a telescope with its own archive, like TESS and JWST, so it
becomes a `Mission`.

**This is a structural move and adds no science.** The reduction, the model (Eq. 29), the trimming, the filter and the
fit are those of ADRs 0011, 0012 and 0014. The unexplained a/R* gap of ADR 0011 (4.47 to 4.53 for the three WASP-43 b
visits against the 4.87 to 4.95 of the TransitFit paper's own HST fit) is unchanged, and the scoreboard's WASP-43 b
a/R* target, which is that single-band HST fit, is still to be replaced (ADR 0023). The acceptance test is therefore
equivalence with the old route, not closeness to a paper.

## Scientific basis
Nothing new. Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139) (Eq. 29, the WFC3 model; read in ADR
0011) and Tsiaras et al., [arXiv:1511.07796](https://arxiv.org/abs/1511.07796) (the Iraclis reduction; ADR 0012). **No
published support** exists for the visit-choice rule below (a limit of five orbits) or for fitting HST beside other
missions in one run (ADR 0014).

## Acceptance test (written before the work)
1. **Pure move.** `validation/scoreboard/dry_run.py` on WASP-43 b, the old route (`mission='external'` with the json
   `reduce_hst` wrote) against `mission='hst'` on the same three visits (`iccz30`, `iccz31`, `iccz32`): **0 differences**
   in the priors table, the filter rows, the detrending list and limits, `ldtk_uncertainty_multiplier`, the `Detrending`
   column of `data_paths.csv` and the hash of every curve file's contents. Allowed and named in advance: the filter's
   label text, the curve file names and the settings json. Any other difference is a bug, or a decision to write down
   here. `dry_run.read_state` is extended first to capture the detrending list, its limits and the `Detrending` column,
   because it cannot today see a curve routed to the wrong model. A check of the check: route one visit to the
   polynomial model and the dry run must report it.
2. **The in-process reduction (ADR 0012's open item).** A real `reduce_hst('wasp43b', visits=['iccz30', 'iccz31',
   'iccz32'])` on `main`: 225 rows; the curves equal the earlier isolated ones (`tests/fixtures/wfc3_visit/`
   `wasp43b_iccz30_white.csv` for `iccz30`, and the earlier `visits.csv`) to 1e-9 in relative flux; Iraclis opens no
   window and writes its figures. If they differ, the difference is reported and decides whether the in-process
   Iraclis is acceptable.
3. **The cache.** A second run reuses the downloads and the reductions: no download and no Iraclis call (a counter in
   the test, the log in the real run).
4. **End to end.** One `firefly('wasp43b', mission='hst')` (about 22 minutes): no traceback, the zip, the folded and
   density plots written, a/R* inside the posterior of the earlier two runs of ADR 0012 (4.47 +0.056 -0.047 and 4.53),
   which says the move changed nothing and says nothing about accuracy.
5. **Mutation checks.** Each of these must fail a test: an HST curve routed to the polynomial model; `timed` left true
   (HST curves then enter the data ephemeris); the LDTk multiplier left at 1 for `mission='hst'`; the cache keyed
   without the Iraclis version; a phase-curve visit let through the automatic choice; `systematics` accepted in an
   external entry.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| `HstMission`, `name = 'hst'`, registered **after JWST and before the external mission** in `MISSIONS` | Filter indices follow registry order, so an existing run with JWST and external curves keeps its indices | Appending last (it would shift the external filters) |
| **Presplit only.** Each visit is one curve, yielded by `presplit()`; `fetch()` yields nothing | A visit must never be cut by `split_lightcurve_file`, which would break the orbit structure and the trimming. `Wfc3Systematics.add()` sees the whole visit before the first orbit and the first exposure of each later orbit are dropped, as ADR 0011 requires | Yielding from `fetch()` |
| **The raw data and the reductions are cached outside the run folder**, per planet and per Iraclis version, in `firefly/data/hst/<planet>/<iraclis version>/`; only the curve csvs go into the run folder | About 200 MB a visit and 20 minutes for three. The run folder is zipped and deleted when `clean` is set, which would throw the reduction away or put 600 MB in the zip. A rerun, a second fit of the same planet and a changed `nlive` then cost nothing | Keeping them under `exo_folder` (as `reduce_hst` does today) |
| **The model and the properties of HST curves belong to the mission.** `HstMission` owns the `Wfc3Systematics` instance and the `extra_detrending['wfc3']` entry; a mission attribute `timed = False` (default `True` in `Mission`), passed through `curve_info`, keeps HST curves out of the data ephemeris; the LDTk multiplier is 10 whenever `'hst'` is in the missions | Today `_measure_ephemeris` finds HST curves by the string `'wfc3'` in `extra_models` and `FitConfig.has_wfc3` reads the external entries' `systematics` key. Both are string matches on another mission's private data and are removed | Keeping the matches and teaching them a second source |
| **WFC3 is removed from external entries**: `systematics`, the `scan` column and `_trim_visit` leave `ExternalMission`; an entry with `systematics` raises an error that says to use `mission='hst'` | `curve_info` keys the extra models by name. An HST mission and an external WFC3 entry would share the key `'wfc3'`, and the second mission's scan table would never be consulted: a failure at fit time or a silent wrong fit. The project keeps no legacy shims (the owner's rule). **Breaking:** json files written by `reduce_hst` stop working | Both routes side by side |
| **Visit choice.** Automatic choice keeps only dedicated transit visits: `select_visits` as now (a whole transit after the first orbit, no secondary eclipse) **and at most five orbits**. `FitConfig.hst_visits` (like `jwst_instruments`) names the visits instead; a named visit is used as given and a visit of more than five orbits is named in a warning | ADR 0011 validated Eq. 29 only on four-orbit transit visits; ADR 0012's default also selected WASP-43 b's two eight-orbit phase-curve visits (`iccza7`, `iccza9`), which carry a phase-curve slope Eq. 29 has no term for, and said so. The limit of five allows one more orbit than the validated four. **It has no published support**: it is a boundary of what was tested | No limit (the phase curves enter by default); a duration rule |
| **Scope: G141 only**; one filter, Iraclis' white-light band (1100 to 1650 nm for the visits tested, read from its own output and required to be the same for every visit); one curve per visit | Unchanged from ADR 0012; spectral bins need a per-bin fit, which is not in scope. Folded mode and its checks follow ADR 0010 | G102, spectral bins |
| `reduce_hst` stays as a public helper that reduces and caches; it no longer writes a json for the external mission | It is the way to reduce without fitting. It returns the folder of the reduced curves | Removing it |
| Documentation, examples 06 and 07, the tests and `CLAUDE.md` are updated in the same change; **0.25.0** is taken by #45 (Kepler, K2, CHEOPS), so this takes the next free minor version at merge (a breaking change below 1.0) | | |

## Amendment 2026-12-13: layout, and base classes for systematics and reductions shared with other missions
The owner asked first for the HST code in a subfolder of `missions/`, and then (asked whether it had to be) chose a **flat layout with base classes to extend**: a mission is one file in `missions/`, and a mission with a systematics model or a reduction of its own has `<mission>_systematics.py` and `<mission>_reduction.py` beside it, each subclassing a base. Done as a pure move plus two extractions, before any acceptance run was read.

| Was | Is |
|---|---|
| `firefly/hst.py` | `firefly/missions/hst_systematics.py` |
| `firefly/hst_reduction.py` | `firefly/missions/hst_reduction.py` |
| `firefly/missions/hst.py` | unchanged (`firefly.missions.hst`) |
| the table and the lookup inside `Wfc3Systematics` | `firefly/missions/systematics.py`, `TableSystematics`; `Wfc3Systematics` subclasses it, with the same table layout (time, scan, t_visit, t_orb) |
| the cache folder, the skip of reduced visits and the refusal of an empty visit list inside `reduce_visits` | `firefly/missions/reduction.py`, `Reduction`; `IraclisReduction` subclasses it (`find`, `fetch`, `reduce`); `reduce_visits` and `cache_folder` remain as thin functions |

`firefly.reduce_hst` is still public. There are no shims at the old paths. **What the reduction base shares is thin and says so:** the cache location convention, its key (the software's version), the skip, and the empty check. Only Iraclis uses it so far; whether it is the right shape is settled by the second reduction (CHEOPS and Kepler need none: their archives give reduced curves).

**What CHEOPS would need from the base, read from the real file** (`tests/fixtures/cheops/kelt11b_transit_default_V0300.fits` on the #45 branch, columns of the light-curve extension): `BJD_TIME`, `FLUX`, `FLUXERR`, `EVENT` and `STATUS` (which `CheopsMission` reads now), and `ROLL_ANGLE`, `BACKGROUND`, `CONTA_LC`, `SMEARING_LC`, `CENTROID_X`, `CENTROID_Y`, `LOCATION_X`, `LOCATION_Y` (which it drops). Maxted et al. (arXiv:2111.08828, read for ADR 0028 only as far as the table there says) describe trends in the count rate with roll angle, background, temperature and position; ADR 0028 left roll-angle terms out because no rule was found and the one visit studied gained nothing from them (308 to 305 ppm). So a CHEOPS model is the same kind of object as WFC3's: a per-exposure table keyed by time (roll angle and the other columns) and a model that divides the flux, with coefficients fitted in [-1, 1] and mapped to physical ones. The base class carries the table, the lookup, the refusal of an unrecorded time and the pickling. **What it does not carry, on purpose:** the model, the mapping of coefficients, the trimming (WFC3's first-orbit rule) and the number of coefficients, which TransitFit counts from the signature of `__call__` and so each subclass writes out; a CHEOPS model with a choice of regressors would need a class made for the choice. K2 is a different case: the K2SFF correction uses an arclength along the star's motion on the detector (arXiv:1408.3853, ADR 0028), which is a column of the K2SFF product and not of the PDCSAP files the K2 mission reads (`TIME`, `PDCSAP_FLUX`, `PDCSAP_FLUX_ERR`, `SAP_QUALITY` in the fixture), so it would need its own product first. **A second real subclass does not exist yet**: the base class is checked with a roll-angle model in `tests/test_systematics_base.py` that is a test double, not CHEOPS science, and whether the base is the right shape is settled when the first real second model is written.

**Checked:** the 408 tests of the first commit pass unchanged in 422 with the new ones; eight mutations of the bases (a lookup that accepts any time, a record that does not sort, WFC3's columns reordered, a cache key without the version, a reduced unit redone, an empty list not refused, a download not checked, a wrong cache folder kind) each fail a test; `validation/scoreboard/dry_run.py` now describes a model by its attributes and not by its pickle, so that moving a class is not a change of the fit (a test moves a class between modules). The acceptance chain is re-pointed at the moved code.

**Correction, 2026-12-15 (advisor review of main).** This ADR said both string matches on `'wfc3'` were removed. **One was not:** `Retrieval.guard_timings` (ADR 0025's ephemeris guard, added by the ExoClock merge, which was written before this ADR) still found HST curves by `extra_models['wfc3']` and the curve's detrending index. It worked only because `HstMission` still used that key. It now reads the curve's `timed` flag like `_measure_ephemeris`, with a test that fails on the old code.

## Amendment 2026-12-13 (advisor review): what the dry run could not see, and the name gates
- **The filter bands.** `read_state` kept only the filter indices, so the dry run could not see the band that TransitFit uses for limb darkening, which is the one place the HST mission and the old external route reach TransitFit differently (`parse_band` on `[lower/10, upper/10]` against `filters.add(('hst', band))`). `dry_run.py` now records the filter file the stopped fit was given (`capture_fit`, `read_filters`; a profile path is reduced to its file name). A mutation that leaves the filters out fails a test. This was done before the acceptance chain reached its dry-run step.
- **Mission-name gates.** `grep -rnE "'external' in|'jwst' in|'tess' in|missions ==|tess_only" firefly/` finds: the LDTk multiplier (`'jwst'` or `'hst'` in the missions; fixed by this ADR), and otherwise only `tess_only` and the external-curves pairing check in `runner.py`. The eccentricity rule (`choose_orbit`) and the error scaling are gated by `fit_eccentricity` and `tess_only`, so an HST-only or HST and TESS fit takes the same path as a JWST or external-curves fit. Only the stale wording of one message (it said "JWST or external curves") was changed. **Not verified by a run:** WASP-43 b's archive eccentricity is about 0, so its dry run cannot tell the two paths apart; a planet with a significant `e` would.

## Expected behaviour
`firefly('wasp43b', mission='hst')` prints the visits kept and left out, with reasons, then one line per visit while it
downloads or reduces (or says it is cached), then the usual stages. A planet with no G141 visit that holds a whole
transit raises before any download. A second run prints that the visits are cached. In a joint fit the HST filter is
folded or fitted by ADR 0010's rules, its curves are not timed for the ephemeris and its limb-darkening uncertainty
is inflated by 10. The first run fetches Iraclis' calibration files (about 530 MB, to the user's home, by Iraclis).

## Verification
Run 2026-12-14 on the frozen snapshot (commit 18839df), after the fit queues; one job at a time. Every check below is a **regression check on our own earlier output** (old route against new route); none uses independent data and **none checks accuracy against a paper**.

| Criterion (written before the work) | Result |
|---|---|
| 1. Pure move: `dry_run.py`, old route (`mission='external'` plus the json) against `mission='hst'`, same three visits | **Met: 0 differences** in the priors, the filter rows (bands included), the detrending list and limits (with the contents of the WFC3 table), the LDTk multiplier, the `Detrending` column and the contents of every curve file. The dry-run tests check that a change in the `Detrending` column, in a model or its contents, in the limits, in the LDTk multiplier and in a filter band each shows as a difference, and a mutation that left the filters out failed one. |
| 2. Real in-process reduction of iccz30, iccz31, iccz32 against the earlier isolated one | **Met: identical** (75 rows each, Time, Flux, Flux_err and ScanDirection to the last digit, the three bands equal); Iraclis wrote its 15 figures, no window opened, the backend was restored (27.6 minutes with Iraclis' calibration files already in the home folder). |
| 3. The cache | **Met in the unit tests** (a counter: a second run downloads and reduces nothing; only a lost visit is redone) **and in the real runs** (the later fits print `already reduced` three times). |
| 4. End to end `firefly('wasp43b', mission='hst')`: no traceback, the zip and the plots written, a/R\* inside the posterior of the earlier two runs (4.47 +0.056 -0.047 and 4.53) | **No traceback; the zip (69 files: settings, filters, fitting mode, the density figures and the posteriors) and the plots were written; 13 minutes on the cached reduction. The a/R\* test as written is NOT met: 4.610 +- 0.058 is outside the first run's posterior** and 1.3 sigma from the second. Those two runs were on 0.15 code with other defaults, so they were never a like-for-like comparison, and the sampler is unseeded (`seed` seeds only the curve sampling). The like-for-like check was run instead, on the same code (0.25.0 and 0.24.0 main) and the same inputs: |
| | old route (0.24.0, one run): a/R\* 4.584 +- 0.059, i 81.216 +- 0.196, Rp/R\* 0.15904 +- 0.00053 |
| | new route, run 1: 4.610 +- 0.058, 81.293 +- 0.194, 0.15904 +- 0.00054 |
| | new route, run 2: 4.620 +- 0.063, 81.342 +- 0.210, 0.1589 +- 0.0006 |
| | The two new-route runs differ by 0.2 sigma in a/R\*; the old route is 0.4 to 0.6 sigma below them (0.026 and 0.036 in a/R\*, 0.08 and 0.13 degrees in i), and Rp/R\* is the same. With one old-route run, a difference of this size cannot be told from sampler scatter, but both new runs being higher is not nothing; the inputs are identical by criterion 1, so a real difference would have to come from outside what the dry run hashes. |
| 5. Mutation checks | **Met**: an HST curve routed to the polynomial model, `timed` left true, the LDTk multiplier ignoring `'hst'`, a cache key without the Iraclis version, a phase-curve visit let through, `systematics` accepted in an external entry, the ephemeris timing HST curves, the registry order, a dry run blind to routing, and (the bases) a lookup that accepts any time, a record that does not sort, reordered WFC3 columns, a reduced unit redone, an empty list not refused, a download not checked, a wrong cache kind: each failed a test. |

**Unit tests:** all 432 pass, the two real TransitFit fits with two processes included (14 minutes 48 seconds on the merged branch). In the acceptance chain's own run those two fits **hung**; the cause was the test harness, not the product: the spawned workers imported the `firefly` of the editable install in the interpreter (another worktree, which has no `hst_systematics`) because the run put the snapshot on `sys.path` by a relative `.`; unpickling the model failed in each worker, the pool lost its tasks and `Pool.map` waited for ever with idle workers (the same test passed on the earlier main only because that tree also had a `firefly.hst`). With an absolute path they pass. The lesson is in `CLAUDE.md`. The end-to-end runs use an absolute path and were never affected.

**Re-reducing a cache written before the `parameters` hash (2026-12-15, code review of main).** The cache check of PR #59 treats a visit whose json has no `parameters` key as not reduced, so every cache made before it is reduced again, over a visit folder that already holds Iraclis' `results/`. That path had never run. It was run on a copy of the WASP-43 b cache (visit iccz30, snapshot of main 0.28.2, 3.8 minutes): Iraclis overwrote its own results without a warning or error (`extracted_light_curves.pickle` and the log were rewritten), the new `iccz30.csv` is **byte-identical** to the old one, and the new json differs only by the added `parameters` key. So no clearing of `results/` is needed. Not tested: a visit whose earlier reduction was interrupted half way through `results/` (the csv and json are written last, so such a visit is reduced again).

**Status.** Accepted on 2026-12-14 with one stated deviation: criterion 4's a/R\* test, as written against the two earlier runs, is not met (above); the like-for-like check replaces it, and the evidence that the move changed nothing is criteria 1 to 3 and 5. The owner can reverse this.

## What would make this wrong
- A dry-run difference outside the named three. Run before any code is merged.
- An in-process reduction that differs from the isolated one: then Iraclis' behaviour depends on how it is called,
  and the move to in-process (ADR 0012) is itself reopened.
- A cache that is keyed too coarsely and returns an old reduction after an Iraclis update; the Iraclis version is in
  the key and a mutation check covers it.
- The visit rule excluding a visit that a user would want (a long single transit): the override exists for it, and
  the warning says how to use it.

**Correction, 0.42.1 (2026-12-22).** The search by name also matched stars whose number only begins the same (WASP-121 for WASP-12); they are now left out ([the review](../review-2026-12-22.md), item 1).
