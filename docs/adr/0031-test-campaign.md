# 0031: A test campaign for the features added in 2026-12

- Status: **Proposed, a future plan** (2026-12-13; the owner: once the current work is finished, plan a few weeks of test runs to find the bugs in every feature added recently). Not started; it begins when the open branches are merged or abandoned
- Date: 2026-12-13

## Feature
In two weeks Firefly gained, or is about to gain, the ExoClock ephemeris (ADR 0025), the archive plumbing (0024), the inclination prior switch (0026), Kepler, K2 and CHEOPS with exposure smearing (0028), the
dry-run and comparison tools, a refactor of the TESS pipeline into the multi-mission one (0029), possibly new detrending limits (0030), on top of the eccentricity rule (0020), the folding fork (0022), the data ephemeris (0015),
HST and JWST modes and external curves (0009 to 0014). The tests so far check the code against fixtures and a few real fits; the live runs found real bugs that no unit test did (big-endian FITS columns, the nearest MAST target being a
Gaia background-star product, a cone that missed a high-proper-motion star, a stale-bytecode mutation result, a filter file header the delimiter sniffer misread). **The plan is to look for the next ones systematically, with real planets,
real servers and real failures, before any of it is declared done.** The goal of CLAUDE.md is the yardstick: `firefly('<planet>')` with nothing edited should reach published values.

## Scientific basis
None of its own: a testing plan. Targets are the published values of ADR 0023 (the consensus of NASA's `ps` and the tuning set's papers; WASP-43 b's a/R\* target is to be replaced by the consensus, see `docs/literature-notes-2026-12-13.md`).
Where a feature rests on a paper the ADR of that feature names it; this campaign does not add claims about them.

## Principles (from the earlier overnight and scoreboard queues, and what went wrong in them)
1. **One frozen snapshot per code version** (`~/DEV/firefly-snap-*`, with the git sha and the TransitFit fork's check in every driver), archive caches dated, and a dated ExoClock table. No package edits while a run is going.
2. **One fit at a time**, a queue script that writes one status line per job, stops after three tracebacks in a row, and never uses `git add -A` on `firefly/`.
3. **Pre-registered pass criteria per test** (below) and every result read, not just the exit code: `firefly()` catches its own exceptions, so an exit code of 0 proves nothing; grep the log for `Traceback`, look at the folded plots, read the warnings the run printed.
4. **A bug is written down when found**: planet, command, snapshot, log excerpt, expected, observed, severity (wrong result / crash / misleading message / cosmetic), in `~/DEV/firefly-runs/campaign/bugs.md`; fixed in its own `fix:` branch with a test that fails first; the failing run is repeated on the fix.
5. **Cost is measured and written down** (hours per run, curves, points, parameters), because the plan itself depends on it.

## The tests
**A. The TESS-only regression battery** (the 14 scoreboard planets, one run each, the merged code against the frozen 0.22.1 baseline of ADR 0023, scored with `score.py` and `compare.py`; about 37 h with WASP-18 b at 11 h and WASP-4 b at 7 h).
Pass: no planet moves away from its target by more than 1 combined sigma and more than the scatter of C; no traceback; the fitting-mode, ephemeris and warning lines are the ones expected. This is what replaces parity.

**B. The mission matrix** (each mode of the table at least once, on a planet where the data are known to exist; hours per run from the baselines):
| Mode | Planet(s) | Checks |
|---|---|---|
| TESS + JWST | WASP-39 b, WASP-43 b | joint fold alignment, `all` mode switch (ADR 0010), eccentricity rule |
| TESS + HST | WASP-43 b, HAT-P-26 b | the WFC3 model, a/R\* shift (ADR 0011, 0014) |
| TESS + ground (external) | WASP-127 b, HAT-P-26 b | external curves, SPEARNET fixtures |
| Kepler | TrES-2 b, Kepler-7 b, KOI-94 d | smearing factor (41, 15, 7), cost, curve count and `curve_sample`, folded mode, quarters, short cadence |
| CHEOPS | KELT-11 b, GJ 436 b, WASP-4 b | the visit search, one curve, glint (the 101 exposures Benz removed), no-transit visits |
| TESS + CHEOPS | WASP-18 b, 55 Cnc e, WASP-43 b | two filters on different bandpasses, shared P and t0 |
| TESS + Kepler | TrES-2 b | two filters; its cost at 41 sub-exposures |
| everything | one planet with TESS, JWST and HST | the all-at-once run of the examples |
Pass: the run finishes, the folded panels are at phase 0, the fitted jitter is not pinned at its limits, a/R\*, i and Rp/R\* are within 2 sigma of the target, and the console, the zip and the plots are the ones the README describes.

**C. Run-to-run scatter** (the number the one-run baseline lacks): four runs each of WASP-39 b, 55 Cnc e, GJ 436 b and KOI-94 d, (0.8 + 0.5 + 0.8 + 1.4) x 4 = about 14 h. Pass/fail is a measurement: the scatter of each parameter over its error,
which every "no worse than the baseline's scatter" rule of ADRs 0023, 0026 and 0030 then uses. Added: the same on a Kepler planet if B shows the fit is cheap enough.

**D. Failure injection** (cheap, the places a user will hit): a planet name with a typo and one with no TIC; a planet ExoClock does not have; MAST, DACE, ExoClock and the NASA archive each unreachable (a blocked host or a bad proxy); an archive cache that is empty, truncated or from another day;
a planet with no transit in the data (CHEOPS eclipse visits only); an upper-limit eccentricity and a planet with no stated error; `auto=False` and `fit_ttv` (the TESS-only features ADR 0029 moves); a KeyboardInterrupt and a restart of a run folder that already exists; `nprocs` 1, 2 and 8 with the spawned workers (the smearing's environment variable, the BLAS warning);
a read-only or full disk; Ctrl-C during a download. Pass: a clear message naming the cause, no traceback to the user for an expected failure, no half-written file that breaks the next run, nothing silently wrong.

**E. The environment**: a clean checkout installed with `uv venv` from `pyproject.toml` on Python 3.11 (and 3.12 if `distutils` allows), the pinned TransitFit fork against upstream, `dace-query` present and absent, pandas 3 and the user's pandas 2.x miniforge, macOS spawn against a forked pool.
Pass: the test suite and a two-planet smoke run pass in each; the failures are written up.

**F. The terminal**: the real run on a terminal, captured with a pty and replayed (the method of `~/DEV/firefly-runs/` notes), for TESS-only, joint and Kepler runs; stage rules, the spinner and the pinned line. Pass: the screens of ADR 0017 to 0019 and nothing new in the log.

**G. Cross-checks of the physics** the new features claim: the data ephemeris against ExoClock on planets observed before and after 2024; the Kepler transit times against the NASA ephemeris (done for two fixtures, to repeat on whole planets); the smearing against a short-cadence fit of the same transits (Kepler-7 b has 6 short-cadence quarters): the long-cadence fit with smearing must agree with the short-cadence one within their errors; CHEOPS against Benz et al.'s k = 0.0463 +- 0.0003 for KELT-11 b (their model has a Gaussian process and ours does not, so a disagreement is expected and to be quantified).

**H. The limb-darkening uncertainty multiplier** (added 2026-12-13 after reading the TransitFit paper and Patel & Espinoza 2022). The paper used a multiplier of 10 on the LDTk uncertainty for all five of its systems, TESS and ground included; Firefly uses 1 for TESS, ground, Kepler and CHEOPS. LDTk's
own errors are +-0.007 and +-0.004 for a Kepler-7 host, while Patel finds empirical-minus-PHOENIX offsets of about 0.1 and 0.2 in the TESS band: at a multiplier of 1 the limb darkening is nearly fixed (15 to 50 sigma from the empirical values), the case Espinoza & Jordan say biases Rp/R\* by up to 3%; at 10 it is 1.5 to 3 sigma. Arms: 1 (now), 10 (the paper), and independent LD (no LDTk), on WASP-39 b,
WASP-43 b, TrES-2 b and KOI-94 d, scored with b and the validity flag as well as the distance in sigma. It couples with the geometry (the b-k-density ridge), so it is read together with ADR 0026's joint geometry test. No paper justifies 10 itself.

**Score with b (added 2026-12-13).** The distance in sigma rewards wide errors: the baselines of 55 Cnc e (b 1.26), KELT-11 b (2.63) and WASP-127 b (1.65) describe no transit (b above 1 + k) and are within 2 sigma of their targets. Every scoring in this campaign reports b and the validity flag of `compare.py`
(`NO TRANSIT`, `grazing`) beside the distance, and the exit criteria count a fit with `NO TRANSIT` as a failure whatever its sigma. The baseline's 39 of 56 within 1 sigma and 54 within 2 therefore overstate the TESS-only pipeline by at least those three planets.

## Schedule (about four weeks, one machine, one fit at a time; the hours are the earlier measurements and PENDING where there are none)
| Week | Work | Machine hours |
|---|---|---|
| 0 | Merge or park the branches; freeze the snapshot and the caches; write the queue scripts and the bug log; run the suites and the dry runs | 1 to 2 |
| 1 | A (the 14 TESS-only planets), then the cheap rows of B (TESS + JWST, TESS + HST, ground) | about 37 + 15 |
| 2 | The rest of B (Kepler, CHEOPS, the joint ones), D by hand while they run, the fixes of week 1 | about 30 |
| 3 | C (the repeats), E, F; the second round of fixes, each followed by the run that exposed it | about 25 |
| 4 | Re-run A and the failed rows of B on the final snapshot; G; the report | about 40 |
Total about 150 to 200 hours of fitting, so four weeks if the machine is used most of the time. The plan is cut where the evidence runs out: if week 1 finds a systematic bug, the later weeks wait for its fix, and the schedule is re-made, not stretched.

## Exit criteria (pre-registered)
- No open bug of the kinds "wrong result" or "crash on a documented use"; the others are listed with their severity.
- A, on the final snapshot, is **no worse than the baseline of 2026-12-13, and has no `NO TRANSIT` fit among the 14 planets (the baseline has three)**: of the 56 values of the 14 planets, 39 were within 1 sigma and 54 within 2 (two beyond: KELT-11 b i, WASP-43 b a/R\*, the latter against a target to be re-chosen); the campaign's total must be at least that, by the same targets.
- Every feature in the Feature section has at least one real run that exercised it and a recorded result; the ones that cannot be exercised (no planet has the data) are named.
- The scatter of C is measured and the "no worse than the scatter" rules are re-scored with it.
- A short report states what was run, what was found, what was fixed, and what is still unverified.

## Expected behaviour
No change to Firefly itself: this is a plan and a log. The bugs it finds become `fix:` changes with their own tests and version bumps.

## Verification
Each test above has its pass criteria; the campaign's own checks are that every run is read (not only the exit code) and that a found bug is reproduced before it is fixed and again after.

## What would make this wrong
- Four weeks is a guess from the baseline's hours; a systematic bug or a slow Kepler fit (41 sub-exposures per point) could double it.
- Real planets cannot find every bug: a planet whose data are unusual (no TIC, no ephemeris, many sectors) is not in the 14; D covers the failures, not the planets. A second set of planets, chosen after ADR 0023's held-out rule, is the follow-up if A passes.
- One run each hides the scatter until C exists, so the first verdicts of A are provisional.
