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
own errors are +-0.007 and +-0.004 for a Kepler-7 host, while Patel finds empirical-minus-PHOENIX offsets of about 0.1 and 0.2 in the TESS band **[Erratum 2026-12-30: read again, Table 2. The offsets are theory minus observed, so the stars have a larger u1 and a smaller u2 than the models; and -0.1 and +0.2 are those of the worst method. For PHOENIX fitted in the way closest to LDTk's they are -0.06 to -0.07 and +0.11. See ADR 0087.]**: at a multiplier of 1 the limb darkening is nearly fixed (15 to 50 sigma from the empirical values), the case Espinoza & Jordan say biases Rp/R\* by up to 3%; at 10 it is 1.5 to 3 sigma. Arms: 1 (now), 10 (the paper), and independent LD (no LDTk), on WASP-39 b,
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

## Addendum 2026-12-15: test J, comparison with published fits (written before any run of it)
**Why.** Tests A to H score a run against published values that came from other data, other priors and other code, so a
disagreement cannot be given a cause. Test J compares with fits whose data and priors are known, one change at a time.
The papers, the register rows (`carz_*`, `hayes_t4_*`, `hayes_t5_*`, `hayes_t7_*`, `a43_t5_*`) and the index are in
`docs/literature.md` and `docs/priors-in-the-literature.md`.

**What exists.**
- **Carter et al. 2024 (arXiv:2407.13893), WASP-39 b: the curves, priors and posteriors of one joint fit are public**
  (Zenodo 10.5281/zenodo.10161743, CC-BY-4.0, `2_WHITE_LIGHT_CURVES/priors-and-posteriors/`, read 2026-12-15). The
  12,189 points are TESS 8,033 (three transits), NIRSpec PRISM 1,465, NIRISS SOSS orders 1 and 2 536 each, G395H NRS1
  and NRS2 315 each, NIRCam F210M and F322W2 250 each, and six NGTS curves (168, 132, 74, 56, 37, 22). Priors (juliet):
  P normal 4.05527655 +- 0.0007 d; t0 normal 2459791.615201 +- 0.1; b truncated normal 0.45 +- 0.1 on 0 to 1; e = 0,
  omega = 90 fixed; stellar density log-uniform 100 to 10,000 kg/m^3; Rp/R\* uniform 0 to 0.3 per curve; quadratic
  limb darkening q1, q2 uniform; jitter log-uniform 0.1 to 10,000 ppm. Posteriors: a/R\* 11.3905 +- 0.0122,
  b 0.44979 +- 0.00225, density 1.69996 +- 0.0055 g/cm^3, P 4.0552842518 d, Rp/R\* per curve (0.14364 TESS to 0.14678 NRS2).
  The paper's text says the GP amplitude prior for JWST is 0.01 to 100 ppm; the file says 0.001 to 100 for NIRISS order 1 (the other curves were not compared): the file is used.
- **A-thano et al. (arXiv:2604.05907), WASP-43 b:** priors in Table 4, results per data set in Table 5 (TESS a/R\* 4.83 +- 0.02,
  i 82.03 +- 0.06; JWST 4.839 +- 0.004, 82.04 +- 0.02). The data sets were fitted separately, so there is no published
  joint fit of WASP-43 b to compare with.
- **Hayes et al. (arXiv:2103.12139), outside the tuning set:** WASP-91 b TESS (sectors 1, 27, 28; 26 transits; Table 4),
  WASP-126 b TESS (Table 5), WASP-96 b JWST and HST (Table 7, a in AU and i only). The discovery paper's values were the
  priors; their widths are not stated.

**J1: the fit engine on Carter's curves.** The 12,189 points go through `mission='external'` (TESS and the seven JWST curves
as eight filters, the six NGTS curves as one filter with six epochs, as Carter shares their limb darkening). Three
differences from Carter are stated now and cannot be removed: the systematics are TransitFit's polynomial per curve and a
jitter term, not Carter's Gaussian processes and linear regressors; TransitFit has priors on a and i, not on density and b,
so the "Carter-like" arm sets P and t0 as Carter did and gives a/R\* and i wide priors; the bands of the JWST curves come from
Carter's wavelength ranges (the F210M, NGTS and TESS bands are to be taken from sources not yet read). Two arms: Firefly's own
defaults, and the Carter-like priors. Run-to-run scatter from test C is the noise floor.
- **Primary criterion (a/R\*):** |difference from 11.3905| at most 0.047, the spread of the six published NIRISS white-light
  a/R\* values (11.372 to 11.419, register `fein_*_a`): a fit inside the spread of published analyses of the same data is as good
  as the published ones agree with each other.
- **Secondary quantities** (b, density, P, each curve's Rp/R\*): no published spread was read, so the criterion is a
  difference at most twice the quadrature sum of Carter's error and the run-to-run scatter of test C, and the difference is
  reported whether or not it passes. The 2 is a choice with no published support.
- **Written beforehand:** if the Carter-like arm passes and the default arm fails, the cause is the priors; if both fail, the
  engine or the systematics model; if both pass, the engine reproduces a published joint fit on the same curves.

**J2: what a user gets.** `firefly('WASP-39 b', mission=['tess', 'jwst'])`, nothing set, against the same numbers. It differs by
the data products (MAST white-light files, not Carter's curves) as well as the fit, so a failure here with J1 passing points at
the data, not the engine. Criterion for a/R\*: the same 0.047.

**J3: WASP-43 b TESS.** `firefly('WASP-43 b')` TESS-only, default and with A-thano's Table 4 priors (P 0.813474 +- 1e-6,
t0 2457423.45 +- 0.002, i uniform 80 to 84, a/R\* uniform 4 to 6, Rp/R\* uniform 0.14 to 0.17, e = 0), against Table 5's TESS values.
Criterion: a/R\* within 0.1 of 4.83 and i within 0.2 degrees of 82.03 (3 to 5 times Table 5's quoted errors, 0.02 and 0.06, because
Firefly's own scatter is not yet measured; a choice with no published support).

**J4: a planet outside the tuning set.** WASP-91 b TESS against Hayes Table 4 needs the same three sectors. Firefly cannot select
sectors, so J4 waits for that (its own ADR) or is run on all sectors and reported as "same planet, more data" without a criterion.

**Rules for reading any of J.**
- WASP-39 b, WASP-43 b and HAT-P-26 b are the tuning set, so J1 to J3 test that the pipeline is right, not that a prior rule
  generalises; only J4 and held-out planets can do that.
- A narrow prior centred on a published value cannot disagree with it. For every parameter report the posterior width over the
  prior width, and count a parameter towards a verdict only if its 1 sigma is below a third of the prior's sigma (a choice made
  to avoid that circularity; no paper supplies it).
- Carter's errors (0.1% on a/R\*) are far below any error Firefly's own output can claim ("too small to quote"), so a difference
  in sigma is not used; differences are in absolute units, against the spread of published analyses.
- Cost: not measured. J1 is about 12,000 points and nine filters; a pilot of one run is timed first. It starts after test C.

## Result of test C (2026-12-16; `validation/scoreboard/test_c_2026-12-15.txt`, `.json` and `_PLAN.md`)
Sixteen runs, four each of WASP-39 b, 55 Cnc e, GJ 436 b and KOI-94 d on main 0.28.3, nothing set but `nlive=800` and `nprocs=8`,
from 2026-12-15 22:50 to 2026-12-16 13:16. Every run exited 0 with no traceback and every planet saw identical data in its four runs.
The criterion was written before the first run (roadmap 0.4): sample standard deviation over the four runs divided by the mean
reported error, at most 0.5. Four runs make each ratio uncertain by about 40%.

| Planet | a/R\* | i | Rp/R\* | Transit (b below 1 + k) |
|---|---|---|---|---|
| WASP-39 b | **0.21** | **0.22** | **0.22** | 4 of 4 (b 0.42) |
| KOI-94 d | **0.42** | **0.33** | **0.48** | 4 of 4 (b 0.45) |
| GJ 436 b | 0.65 (fails) | 0.73 (fails) | **0.16** | 4 of 4 (b 0.83) |
| 55 Cnc e | 0.64 (fails) | 1.13 (fails) | 0.79 (fails) | **0 of 4** (b 1.9) |

**What the numbers show.**
- The sampler's scatter alone is under half the reported error for WASP-39 b and KOI-94 d, and over it for the geometry of GJ 436 b and
  for everything on 55 Cnc e. A single run's best-fit a/R\* and i for GJ 436 b is reproducible to about two thirds of its own error.
- GJ 436 b's impact parameter is stable (sd 0.015) while a/R\* and i move together: the scatter is along the a/R\*-i degeneracy.
- **55 Cnc e fails ADR 0031's own rule in every run: b is above 1 + k, so the fitted geometry is not a transit** (inclination 48 to
  72 degrees against a consensus of 84.65). The inclination scatter (9.9 degrees) is as large as its reported error (8.8).
- The four-run means differ from the scoreboard consensus by more than the scatter for KOI-94 d (a/R\* -2.7, i -0.96 degrees, Rp/R\*
  +0.0027: 3.3, 6 and 4.3 times the run-to-run sd), so that offset is systematic, not sampler noise. GJ 436 b's offsets are about its
  scatter. WASP-39 b is 0.135 above Carter et al.'s a/R\*, two sd of its scatter and 0.4 of one run's error.
- The 0.24 refit of KOI-94 d (a/R\* 27.17) is 1.6 above the highest of the four runs (25.56) and 3.2 sd above their mean, with identical
  ephemeris lines in the log: unexplained (a tail of the sampler, or a change between 0.24 and 0.28; neither was tested).
- Runtimes were stable (WASP-39 b 45 to 48 minutes, GJ 436 b 49 to 52, KOI-94 d 74 to 79) except 55 Cnc e run 2, 88.5 against about 30.

**What it does not show.** One code version and one `nlive`; whether `nlive` 1600 lowers the ratios was not run (roadmap 0.4); four planets
chosen for cost, not at random; the ratio of the reported error to the true error needs the planet's truth, which these planets lack, so
"over 0.5" says the best-fit value is not reproducible, not that the error is wrong. The cause of 55 Cnc e's non-transit (a shallow
transit and a 20% inclination prior, ADR 0026) is a reading of the numbers, not a test.

**What it changes.** The "no worse than the baseline's scatter" rules of ADRs 0023, 0026 and 0030 now have numbers. 55 Cnc e is the
case ADR 0026 needs to be tested on. KOI-94 d's offset from the consensus is the next item to explain.

## Finding during test A (2026-12-16): every non-transit fit has curves normalised to the wrong level
Found while reading the WASP-127 b run of test A (all from the saved outputs of finished runs; no new fit). It **revises the reading of
the non-transit results above and in ADR 0026**, which attributed them to the inclination prior and the b-k-density ridge of low-signal planets.

| Run | Curves | Curves whose fitted flux level is wrong (median more than 5% from 1) |
|---|---|---|
| WASP-39 b, GJ 436 b, KOI-94 d (4 runs each), HAT-P-26 b, GJ 3470 b | 8, 14, 9, 3, 33 | **0 in all 14 runs** (all are transits) |
| 55 Cnc e, runs 1 to 4 | 122 | 102, 93, 105, 100 (medians as low as 0.50) |
| KELT-11 b | 21 | 18 (medians from 0.63) |
| WASP-127 b | 30 | 6 (medians 0.60, 0.63, 0.84, 0.89, 1.16, 1.31) |

- **The separation is complete over 20 runs:** the six runs with wrong-level curves are the six that fit no transit, and the 14 runs with none are
  all transits. The 0.22.1 baseline's failures are the same three planets.
- **WASP-127 b in detail.** The folded data show a clear dip (6997 +- 18 ppm in the 2131 points with |phase| below 0.012), yet the model of the reported
  "best fit" is exactly flat. TransitFit reports `Best` as `results.samples[np.argmax(results.logl)]` (`output_handler.py`), so a flat best fit means the
  last stage never found the transit. On the 35,017 points within 5% of 1, the published geometry beats a flat line by delta chi-squared = 383,626.
  The first stage of this run had 5 of 7 batches at the transit (a/R\* 7.9 to 8.15, i 88.3 to 89.9, Rp/R\* about 0.099, b below 0.25, the published
  values) and 2 batches (3 and 6) at non-transit solutions (b 1.75 and 1.91). The six wrong-level curves could be the curves of those two batches (two batches hold about 8 or 9 of the 30 curves); that match was not checked.
  For each of them the fitted normalisation constant `norm` differs from the typical one by exactly the level offset (0.60, 0.63, 0.83, 0.90, 1.17,
  1.32 times it), spread over the whole of its uniform prior (0.5 to 1.5 times the median flux): it looks like an unconstrained prior draw. No detrending coefficient is at
  its limit of +-1000, so this is not the runaway of ADR 0030. In 55 Cnc e 39 to 40 of 40 first-stage batches are non-transit; in KELT-11 b 5 of 5.
- **What this does not show.** *Why* those batches leave `norm` unconstrained is **not known**. Candidates, none tested: the likelihood is flat there; the
  sampler stops early; a batch that begins on the non-transit plateau never leaves it; the normalisation is handled differently in a failing batch. No
  dynesty plateau warning is in any log (the console hides some warnings, so that is not evidence). The folded stage then inherits curves that are not
  at 1, which is consistent with a flat final model but is also untested.
- **Two candidate detectors, measured on the 20 saved runs (2026-12-16; no fit, no code change).** (a) A curve whose median normalised flux is more than 5% from 1:
  6 of 6 failing runs, 0 of 14 clean (a 5% threshold chosen after seeing the data, with the lowest clean run at 0.99 to 1.01: not yet a tested threshold). (b) The existing
  `alignment.batch_gaps` (ADR 0016) applied to the first-stage batches (`plots/posteriors/unfolded/`), which today it never reads: 2 of 6 failing runs
  (WASP-127 b and one run of 55 Cnc e, both on the inclination), 0 of 14 clean, because 55 Cnc e and KELT-11 b fail with every batch non-transit, so the
  batches agree with one another. **Detector (a) separates these runs and (b) does not**; neither has been tried on a planet outside these four batteries, and the
  clean runs are few planets (WASP-39 b, GJ 436 b, KOI-94 d, HAT-P-26 b, GJ 3470 b). A check built on (a) needs its own ADR and an acceptance test written first
  (roadmap stage 3), with the remaining test A planets as the first out-of-sample data.
- **What it changes.** ADR 0026's "low-signal planet" reading does not fit KELT-11 b (target depth 0.26%) and WASP-127 b (1%): both have strong signals.
  ADR 0026's A5 arm rescued WASP-127 b with tight priors, which fits a sampler that is only trapped when the prior volume of the plateau is large,
  but that is also a reading, not a test. The "cause of 55 Cnc e's non-transit" paragraph above (a shallow transit and a 20% inclination prior) is
  superseded as a hypothesis by this one, which the data separate better.
- **Pre-registered next steps.** (1) Read TransitFit's handling of `norm` in the first stage (no fit). (2) Run TransitFit directly on one failing batch of
  WASP-127 b (batch 3: its split curves and priors are in the run folder), with nothing changed, three times; if `norm` comes back at the prior draw
  each time, the failure is reproducible and cheap to study. (3) Only then change anything, on its own branch, with the failing batch as the test.
  (4) Whether the failure rate depends on the planet is read from the rest of test A (the ten planets queued).

- **Step (1) done, and what the saved runs say (2026-12-17; reading and re-analysing existing output, no fit, `validation/scoreboard/flat_models.py`, output in
  `flat_models_2026-12-17.txt`, 78 zipped runs of 14 planets).**
  - **A wrong-level curve is a flat-model curve.** All 1,213 curves more than 5% from 1 have a fitted model with no transit in it (every point of `Best fit curve`
    within 1e-7 of 1). A further 425 flat-model curves happen to lie near 1, so the level check is a lower bound on the flat ones. No curve with a transit in its model is
    at a wrong level (0 of 2,117).
  - **A flat model is a planet that misses the star.** In 19 of 19 runs with flat models the fitted impact parameter b = a/R* cos i exceeds 1 + Rp/R* (55 Cnc e 12 of 12 runs, KELT-11 b
    4 of 4, WASP-127 b 3 of 4); in 0 of 59 other runs. So the failing fit is not a shallow transit it could not see: its answer is a geometry (WASP-127 b: a/R* 6.4, i 61.8, b 3.1) that
    has no transit at all, and `norm` is wrong because a curve with a flat model feels no pull on it.
  - **The failing first-stage batches never constrained their nuisance parameters.** The detrending coefficients of the batches whose own geometry misses the star (b above 1.2; 365 batches)
    have a median |d| of 472 and a 68% interval 1,329 wide; for a uniform prior on [-1000, 1000] those would be 500 and 1,360. The other 752 batches have a median |d| of 9 and a width of 19.
    The failing batches therefore return their prior on those parameters: the likelihood did not depend on them.
  - **TransitFit's code (read, pinned fork).** `estimate_normalisation_limits` gives `norm` a uniform prior from 0.5/max to 1.5/min of the flux (about 0.5 to 1.5 times 1/median: batch 3 of
    WASP-127 b returned 2.8e-5 to 6.3e-5 for curves whose 1/median is 4.4e-5). The nth-order detrending function has no free constant, so `norm` is the only level parameter. In
    `_likelihood.find_likelihood` a curve whose model is flat (every point within 1e-7 of 1) adds 1e7 to chi-squared **instead of** the chi-squared of the data, so on a flat model the
    likelihood does not depend on the curve's `norm` or detrending coefficients: a flat likelihood in exactly the parameters that came back at their prior.
  - **A candidate mechanism that the data reject.** That the flat branch (1e7) could beat a transit model with badly chosen coefficients was tested on real curves of WASP-127 b, KELT-11 b, WASP-39 b and 55 Cnc e:
    with the two coefficients drawn uniformly from [-1000, 1000], chi-squared against a flat model is about 1e6 (2e3 for 55 Cnc e), always below 1e7. The 1e7 plateau is therefore the worse place to
    be for every curve, and the sampler should climb off it. **Why a failing batch ends on the plateau is still not known.** A second candidate is also rejected: that the run starts with every live
    point on the plateau. From the priors in each run's `Priors.csv` (a and the inclination Gaussian, a/R* from the run's own ratio, inclination capped at 90), the prior mass with b below 1 + Rp/R* is 0.34 for
    WASP-127 b, 0.47 for KELT-11 b and 0.60 for 55 Cnc e (0.25 for WASP-39 b, which fits), so 800 live points drawn from the prior could not all be flat (0.66^800). What is left: the sampler stops
    before it climbs, or the first-stage batch that failed is not behaving as its priors and the likelihood above imply (its a and inclination posteriors are wide, 5.2 +3.5/-0.8 and 70 +8/-11 for batch 3,
    while its detrending coefficients and `norm` are at their prior, so the likelihood there is flat in them even where the model has a transit).
  - **Next (still before anything is changed).** Step (2) now has a sharper question: for batch 3 of WASP-127 b, the log-likelihood of the live points at the start and the end (is every one of them at
    -n x 5e6?, and does the likelihood of a b < 1 draw depend on its detrending coefficients at all?). The second can be answered without a fit: evaluate TransitFit's `find_likelihood` for batch 3's curves
    at a good geometry (a/R* 7.95, i 88.3, Rp/R* 0.099) with the coefficients varied. The level check of ADR 0034 stands; a b > 1 + Rp/R* check on the fitted
    result is a candidate second detector that separates these 78 runs perfectly, but it is measured on the same runs it was found on, so it is not yet a test.

- **WASP-18 b's fit is biased by its window (2026-12-17; no TransitFit run, `validation/scoreboard/window_refit.py`).** The README figure of 0.31.0 was first WASP-18 b, and the owner saw a bad fit and suspected the detrending.
  - **What the fit shows.** TESS-only, 224 curves, baseline run: Rp/R* 0.09919 +- 0.00007, a/R* 3.394 +- 0.012, i 83.14 +- 0.14, b 0.406, against the consensus of the scoreboard (`consensus_2026-12-11.csv`) of 0.09716 (spread 0.0009), 3.566 (0.096), 84.95 (1.2) and a b target of about 0.31.
    The formal errors are far smaller than those gaps (Rp/R* is 28 sigma off). The folded residuals are structured, beta = 7.9 on the density figure, and binned by phase they swing +-250 ppm with a standard error of 10 ppm a bin: positive near phase -0.25 and +0.3, negative near -0.1, +0.1 and at both edges (+-0.5, the secondary eclipse, -300 ppm).
  - **Cause.** The window is +-6 transit durations (`window=12`, `t14` the archive duration), 13 h either side for WASP-18 b, longer than half its 22.6 h period: every one of the 224 curves spans the whole orbit (a median phase span of 0.999), with the secondary eclipse at its ends and the phase curve (ellipsoidal and thermal, a few hundred ppm) across it. The per-epoch quadratic cannot follow those, and the transit absorbs the mismatch.
  - **The re-fit reproduces TransitFit and then moves with the window.** Fitting the run's own raw split curves with batman (limb darkening, e and w as fitted) and a per-epoch quadratic solved linearly, geometry free: window +-0.5 phase gives 0.09921 / 3.396 / 83.16 (TransitFit 0.09919 / 3.394 / 83.14: the same model); +-0.30 gives 0.09802 / 3.447 / 83.74; +-0.15 gives 0.09751 / 3.468 / 83.97; +-0.10 gives 0.09735 / 3.473 / 84.03.
    Keeping the whole orbit but adding three harmonics to the baseline gives 0.09757 / 3.464 / 83.93 (0.09739 with the eclipse masked). Narrow windows and harmonics agree with each other, and with the consensus, within its spread.
  - **It is not general.** The same re-fit on WASP-43 b (a window of 0.71 of an orbit) and WASP-4 b (0.81) moves Rp/R* by under 0.1% from the full window to +-0.15 phase (0.15819 to 0.15831; 0.15235 to 0.15218). Median window span as a fraction of the orbit, baseline runs: 55 Cnc e 1.00, WASP-18 b 1.00, WASP-4 b 0.81, KELT-11 b 0.75, WASP-43 b 0.71, TrES-3 b 0.54, WASP-127 b 0.52, Kepler-7 b 0.52, then 0.35 or less. WASP-18 b is the bright star with a large phase curve against its noise (624 ppm a point, 144,000 points).
  - **What is not shown.** That a narrower window is right for every planet (the other 13 were not re-run with it); the mechanism for 55 Cnc e (a stripe fold, no transit) is separate (above). The phase-curve amplitudes are my reading of the residuals, not a measurement. The consensus is spread-limited (WASP-18 b: 6 Rp/R* values).
  - **Next.** An ADR for a window that stops short of the secondary eclipse (roadmap, TESS improvements) with the pre-registered test: WASP-18 b moves into the published spread and the other planets do not move by more than their errors.

## Expected behaviour
No change to Firefly itself: this is a plan and a log. The bugs it finds become `fix:` changes with their own tests and version bumps.

## Verification
Each test above has its pass criteria; the campaign's own checks are that every run is read (not only the exit code) and that a found bug is reproduced before it is fixed and again after.

## What would make this wrong
- Four weeks is a guess from the baseline's hours; a systematic bug or a slow Kepler fit (41 sub-exposures per point) could double it.
- Real planets cannot find every bug: a planet whose data are unusual (no TIC, no ephemeris, many sectors) is not in the 14; D covers the failures, not the planets. A second set of planets, chosen after ADR 0023's held-out rule, is the follow-up if A passes.
- One run each hides the scatter until C exists, so the first verdicts of A are provisional.

## HAT-P-36 b, a planet from outside the campaign (criteria written 2026-12-23, before any fit of it)
Janiak et al. 2026 (MNRAS, stag2198, a SPEARNET paper that cites Firefly) fit 149 transits of it with TransitFit, 42 of them from TESS sectors 22, 49 and 76, which they cut with Firefly. `firefly('HAT-P-36 b')` therefore starts from the same data, and no setting of Firefly was ever chosen on this planet. The owner proposed it.

**Their TESS-only solution is not used as the reference.** a/R\* 4.35 +- 0.04, i 89.3 +- 1.0 and Rp/R\* 0.1080 +- 0.0007 (Table 5 and 6) give a transit of 2.61 h. The five earlier solutions in their Table 5 and their own from the ground give 2.26 to 2.36 h (first to fourth contact, circular orbit, our arithmetic). They put the difference down to the light of a neighbour, which makes a transit shallower and not longer.
Their limb darkening for TESS, u0 1.417 and u1 -0.417, is also far from theirs in the bands beside it (0.52 to 0.76 and 0.05 to 0.14), and adds up to 1.000, the edge of what the quadratic law allows.

`firefly('HAT-P-36 b')`, nothing else set, all transits:
1. **The transit is found:** the verdict is not `no valid solution` (a repaired fit counts, and is said to be one).
2. **The duration** from the fitted a/R\*, i and Rp/R\* is within 2.26 to 2.36 h, or within three of its errors of that range.
3. **The geometry:** a/R\* is within 4.63 to 4.99 or within three of its errors of it. (Wang et al. 2019 give 4.665 +- 0.035, Kokori et al. 2023 4.67 +- 0.04, Chakrabarty and Sengupta 2019 4.950 +- 0.042: they disagree with each other by five errors, so there is no single value.)
4. **The radius:** Rp/R\* is within 3 combined errors of 0.1186 +- 0.0012 (Bakos et al. 2012) or 0.1192 +- 0.0010 (Wang et al. 2019), both in Sloan i, the nearest band.
5. **The period** measured from the lightcurves is within 3 combined errors of 1.327346813 +- 0.000000097 d (Kokori et al. 2023).

**Added after a first look at the data, before the full fit (2026-12-23).** The criteria above stand as written; criterion 2 was found to be a poor yardstick:
- **Its range takes the orbit for a circle.** NASA's archive has e = 0.063 +- 0.021 and w = 51 degrees, and Janiak et al. held these. With them the published solutions give 2.15 to 2.25 h (the archive states 2.232 h) and Janiak et al.'s TESS-only one 2.48 h. The fit is therefore also compared with 2.15 to 2.25 h; both are reported.
- **The same factor, 1.051, may explain the two groups of published a/R\*** (4.67 with e = 0.063, 4.95 for a circle would be 4.71). That is our inference; the papers were not read for it.
- **The TESS data have a transit of about 2.2 h.** All 43 transits that Firefly cuts, each divided by a quadratic fitted outside the transit and folded: the flux is back at 1 from 1.15 h after the middle on (+271 +- 206 ppm at 1.15 h, -443 +- 225 at 1.20, +224 +- 226 at 1.25), and -2101 +- 224 ppm at 1.05 h. A transit of 2.48 h or more would still be thousands of ppm deep at 1.15 h.
- **The fast fit of the folded curve** (ADR 0045, 2 seconds, limb darkening fitted) gives Rp/R\* 0.1219 +- 0.0010 and, for a circle, a/R\* 5.15 +- 0.09 with b near 0, which is 4.90 with the eccentricity. So the depth from TESS agrees with the depths from the ground, and there is no sign of the 18% of foreign light that 0.1080 would need. **Why Janiak et al.'s TESS fit came out as it did is not known**: only its result is published.

**The rest of the paper, and its transit times (2026-12-23, `validation/hatp36/times.py`).** Table F1 has all their mid-times, 148 of them readable; none of what follows is judged by the criteria.
- **On the same TESS transits Firefly's times are the steadier.** 35 transits are in both. Theirs scatter by 1.94 min about a constant period (1.00 without the two beyond 3 min, which are 6 and 8 min off), Firefly's by 0.77 min. Their quoted errors (median 0.48 min) would have to be 6.9 times larger to describe the scatter; Firefly's (0.79) describe it.
- **The period they quote is not that of their times.** Equation 2 and the abstract's analysis give 1.3274274 +- 0.000035 d. A line through Table F1 gives 1.3273475 +- 0.0000001 d, as in the older papers. With Equation 2 their own transits come out between 285 min early and 156 min late; with the older ephemeris they are within 14 min. Their Section 6 calls the period consistent with the others.
- **No changing period**, by their analysis and by `period_change` on their times.
- **The 61.3 day signal is not shown to be real by our test:** with the times shuffled, a peak as high turns up somewhere in 28% of the cases (they quote 4%, by a formula and over their own range of frequencies). It is absent from Firefly's times of the TESS transits (power 0.009).
- **Two batches of their ground curves have different geometries**, a/R\* 4.32 and i 83.2 (Figure G2) against 4.77 and 89.8 (Figure G3), many errors apart; the combined 4.795 +- 0.003 is above both. This is what ADR 0016 warns about in our runs.
- **Radii of neighbouring bands differ by far more than their errors** (Sloan r 0.1180 +- 0.0001, Johnson R 0.1271 +- 0.0003), and the atmosphere model needs the errors 17 times larger. TransitFit's errors of Rp/R\* for each filter are not to be read as the uncertainty between filters, in Firefly's joint fits of ground curves either.
- The manuscript is the unedited one, and some numbers differ between abstract and text (the amplitude 2.40 and 1.75 min, the molecular weight 2.22 and 2.19).

**Results (2026-12-24, 0.60.0, `~/DEV/firefly-runs/hatp36_1223`): two whole fits of `firefly('HAT-P-36 b')`, 50 minutes each, 43 transits. Four of the five criteria are met; criterion 2 is not, as written.**

| | Run one | Run two | Published |
|---|---|---|---|
| Rp/R\* | 0.12176 +0.00038 -0.00034 | 0.12171 +0.00037 -0.00034 | 0.1186 +- 0.0012, 0.1192 +- 0.0010; Janiak et al. from TESS 0.1080 +- 0.0007 |
| a/R\* (converted, e 0.063) | 4.87 +0.11 -0.12 | 4.87 +0.11 -0.12 | 4.665 to 4.950; Janiak et al. from TESS 4.35 +- 0.04 |
| i | 88.93 +0.74 -0.98 | 88.88 +0.76 -0.99 | |
| Duration | 2.233 h | 2.233 h | 2.225 +- 0.007 h in the data; 2.48 to 2.61 h from Janiak et al.'s TESS fit |

1. **Met:** `no inconsistency found` in both, neither repaired. The folded plot was looked at: flat residuals, beta 0.98.
2. **Not met as written:** 2.233 h is 0.027 h under the range of 2.26 to 2.36, about four of its errors (0.007 h, from the data's own duration). It is inside the 2.15 to 2.25 h that the same papers give with the eccentricity, as added before the fit, and within 0.4% of what the data show.
3. **Met:** 4.87 is within the range; 1.6 combined errors from Wang et al. and Kokori et al., 0.6 from Chakrabarty and Sengupta.
4. **Met:** 2.5 combined errors above Bakos et al. and 2.4 above Wang et al. Both runs lie on the same side of both papers, so a small real difference is not excluded.
5. **Met:** the period of the lightcurves, 1.32734722 +- 0.00000019 d, is 1.9 combined errors from Kokori et al.'s. The fit's own, 1.32734698 +- 0.00000009, is 1.3 away, but its prior is ExoClock's and it is no separate evidence.

**What it shows:** on a planet no setting was chosen on, from the TESS data Janiak et al. used, the defaults give the published depth and geometry where their TESS-only fit does not. The two runs agree within 0.2 of their errors. The errors of a/R\* and i are wide because b is near 0; the eccentricity's error is in a/R\*.

**What it suggests for Firefly** (roadmap): the verdict could compare the duration of the fitted transit with that of the archive and of the data, since the duration is what a lightcurve measures best, and could flag limb darkening at the edge of what the law allows. Either would have flagged the TESS-only solution of this paper.

The values of the older papers are as Janiak et al. quote them; those papers were not read. How far the fit is from Janiak et al.'s own TESS-only, SPEARNET, VarAstro and combined solutions is reported and not judged.

## The scoreboard again, on 0.66.0 (criteria written 2026-12-24, before the runs)
Much has changed since the baseline of 2026-12-13 (0.22.1): the window cap, circular orbits, the archive's eccentricity, the middle of the posterior as the result, a repair, and now the bound on the level. No set of fits has been made with all of them. This is exit criterion A of this campaign, and the project's goal in one table.

**The runs.** `Queue()` with the fourteen planets of ADR 0023 and no setting at all, on a frozen copy of 0.66.0 (`nlive` 800 and 8 processes are now the defaults, as the baseline had). Twice, each in a folder of its own: the first tonight, the second after it. WASP-18 b is in both this time. Read with `validation/scoreboard/reported.py`, against the targets of ADR 0023, by what a run reports: medians since 0.52, and for the baseline its highest-likelihood values, as it reported them.

**The baseline by the same script:** 3 of 14 planets without a transit (55 Cnc e, KELT-11 b, WASP-127 b); of 56 values 39 within 1 sigma and 53 within 2; the middle distances of the three shapes from the target are 1.81% (Rp/R\*), 2.26% (a/R\*) and 0.68% (i).

**Criteria:**
1. **Every planet has a transit in both runs.**
2. **At least as many values are close as in the baseline:** 39 within 1 sigma and 53 within 2, of 56.
3. **The middle distance in percent is smaller for each of Rp/R\*, a/R\* and i.** Sigma rewards wide errors and this does not.
4. **No planet that had a transit gets worse** in any parameter by more than 1 sigma of its distance and by more than the two runs differ.
5. **The verdict is right to doubt:** a planet that is over 3 sigma or 10% off in Rp/R\* or a/R\* is not called `no inconsistency found`. Known beforehand: KELT-11 b's Rp/R\* is 10% under the consensus, which rests on data that are not TESS's (`docs/literature-review-2026-12-21.md`).
6. The two runs of a planet agree within 1 error in Rp/R\*, a/R\* and i. HD 3167 b, which did not, is not among the fourteen.

Each is reported as met or not. The targets are those of 2026-12-11 and are not touched, though some are doubtful.

**After the first of the two runs (2026-12-25, `validation/scoreboard/reported_0660_round_one_2026-12-25.txt`).** This is not the result: 1, 4 and 6 need the second run, which had begun.
1. A transit in all 14, where the baseline had 11.
2. **Half met:** 42 of 56 values within 1 sigma (39 asked), but 50 within 2 (53 asked). The errors are smaller than the baseline's where it had missed the transit, whose very wide errors counted as close.
3. Smaller for all three: Rp/R\* 1.04% (1.81%), a/R\* 2.05% (2.26%), i 0.44% (0.68%).
4. None of the 11 planets that had a transit is worse by the rule. The two values the script marks (55 Cnc e's a/R\*, KELT-11 b's Rp/R\*) are of planets that had none.
5. **Not met:** KELT-11 b (Rp/R\* 3.6 sigma and 9.6% off), as known beforehand, and WASP-43 b (a/R\* 3.07 sigma and 2.5% off) are both called `no inconsistency found`. 55 Cnc e (a/R\* 19% off) is questioned.

**The result, both runs (2026-12-25, `validation/scoreboard/reported_0660_both_rounds_2026-12-25.txt`; the values are the means of the two).**
1. **Met.** A transit in all 14 planets in both runs, where the baseline had 11. No fit had to be repaired.
2. **Not met.** 42 of 56 values are within 1 sigma (39 asked), but 50 within 2 (53 asked). Each run by itself gives 42 and 50, and 41 and 50. Of the six beyond 2 sigma four belong to the three planets whose transit the baseline had missed (55 Cnc e's a/R\* and i, KELT-11 b's and WASP-127 b's Rp/R\*); there an Rp/R\* 47% off (WASP-127 b) counted as 1.6 sigma, as its errors for these three were from 6 to over 100 times larger. The other two are WASP-39 b's Rp/R\* (2.1, 1.9 before) and WASP-43 b's a/R\* (3.0, 3.1 before). So the count of 2 sigma rewarded the baseline for its failures, and was a poor yardstick; it stays not met.
3. **Met.** The middle distances are Rp/R\* 1.15% (1.81%), a/R\* 2.05% (2.26%) and i 0.47% (0.68%).
4. **Met.** None of the 11 planets that had a transit is worse by over 1 sigma in any parameter.
5. **Not met.** KELT-11 b (Rp/R\* 3.5 sigma, 9.5% off) and WASP-43 b (a/R\* 3.03 sigma, 2.5% off) are called `no inconsistency found` in both runs. 55 Cnc e (a/R\* 20% off) is questioned in both.
6. **Met.** The two runs agree within 1 error everywhere. The furthest are GJ 3470 b's Rp/R\* (0.95 of the smaller error) and 55 Cnc e's (0.84); the other 12 planets agree within half an error in all three.

**So four of six are met.** Exit criterion A of this campaign asks for no fewer than 39 within 1 sigma and 54 within 2, and no planet without a transit: the first and the last hold and the second does not. **The owner accepts this for the release planned for January 2027 (2026-12-25)**, with the second recorded as not met. What is left is not chance, as the second run repeats it: 55 Cnc e's shape, KELT-11 b's radius, for which TESS and the published value disagree, and WASP-43 b's a/R\*, whose target is doubtful.
