# Roadmap

## The goal, and how we get there (2026-12-10)

**Goal (owner):** choosing a planet is all a user has to do; Firefly does the rest, accurately, checked
against published papers, with priors chosen from what fitting other planets has taught us.

**Where we are.** `firefly('<planet>')` works for TESS. It is checked on a handful of planets, mostly with one
unseeded run each, so we cannot yet say how often it is right. Most prior widths are arbitrary (table below),
and the one default we have examined closely, the eccentricity, was wrong for the case we tested it on
(ADR 0020). Using several missions still needs the user to ask for them and, for HST, to reduce the data.

### The loop
Every improvement goes round this once. It is deliberately slow to accept a change.

1. **Score.** Fit every benchmark planet with `firefly('<planet>', ...)` and nothing hand-edited, at least
   twice each. For a/R\*, i, Rp/R\* and P record the distance from the published value in combined sigma, the
   run-to-run scatter, and whether the run's own checks fired (batches, fold, jitter at a limit).
2. **Take the worst failure** and find its cause by changing one thing at a time.
3. **Propose one general rule**, with an ADR: what the papers say, and an acceptance test written first.
   A rule is about a kind of planet or data, never a patch for one name.
4. **Check it without real data** where possible: inject known values and see that they come back with
   honest errors (0.5 below).
5. **Re-score the tuning planets, then the held-out planets.** Accept only if the tuning set improves and no
   held-out planet gets worse.
6. **Record** the score with the commit, so the next round has something to beat.

### Rules that keep it honest
- **Tune and test on different planets.** WASP-39 b, WASP-43 b and HAT-P-26 b have shaped the code, so they
  are the tuning set. A held-out set is chosen and written down **before** it is ever fitted. Without this,
  "learned from other planets" means fitted to three planets.
- **Learn rules from populations, never a planet's own earlier fit.** The SPEARNET tables are Firefly's own
  output, and using their eccentricity errors as measurements would have been circular (ADR 0020).
- **Compare with independent data.** A published value from other data, or a different kind of observation:
  the Spitzer eclipse time showed the failed e = 0.5 fits were impossible when their own statistics did not.
- **Every default prints what it chose and why**, and can be overridden. "Done for you" must not mean hidden.

### Stages
Each stage ends with a measurable statement. The numbers are proposals for the owner to change.

| Stage | Work | Done when |
|---|---|---|
| 1. A scoreboard | The tuning set scripted and scored (0.6), run-to-run scatter measured (0.4); a held-out set of about 10 planets chosen to include one without timing variations, one with a detected eccentricity, a grazing orbit, a faint host and a long period, each with published values in the register | One command produces the table; we know the scatter of every number in it |
| 2. Priors that come from measurements | Replace each arbitrary width with a rule, one ADR each, worst first (table below) | Every prior's width traces to a published error or a stated population rule; no tuning planet gets worse |
| 3. A fit that judges itself | The diagnostics report in every run (0.1), calibrated thresholds (0.3), a plain verdict: trust, caution or do not use, with the reason | On injected failures it says "do not use" at the false-alarm and miss rates fixed in 0.3 |
| 4. A fit that repairs itself | When a check fails, one automatic, announced retry chosen by the cause (for example folded to `all`, ADR 0010 already does this ahead of the fit) | Fewer held-out failures than stage 3, with no silent change of any setting |
| 5. All the data without asking | Find every usable TESS, JWST and HST observation for the planet and choose the settings, nlive and processes included | `firefly('<planet>')` alone uses them; on the held-out set at least 9 of 10 agree with published a/R\*, i and Rp/R\* within 2 sigma |

### Priors still to be justified
What `PriorBuilder` and `FitConfig` do today.

| Prior | Today | Likely basis for a rule |
|---|---|---|
| e, omega | **done for multi-mission fits** (ADR 0020); TESS-only still half the value | the same rule on TESS, once scored; upper-limit flag |
| inclination | Gaussian, 20% of the value (88.6 +- 17.7 degrees for HAT-P-26 b) | the archive's error, with a floor; a geometric limit at 90 |
| a | Gaussian, 20% of the value | **examined (ADR 0027, proposed): no change.** The density gives what the archive's a already carries (it is Kepler's third law on the same host values), and an independent host's density is no closer to other papers' fits (median 8.4% against 8.0%) |
| Rp/R\* | uniform, 0.5 to 1.5 times | probably adequate; check on grazing orbits |
| P, t0 | measured from the data when possible (ADR 0015); else P x 1e-3 or the archive error | calibrate the mid-time errors, which came out up to 2.5 times too small (`validation/`) |
| limb darkening | LDTk, uncertainty times 10 for JWST and HST | **the TransitFit paper used 10 for all five of its systems, TESS and ground included** (`docs/literature-notes-2026-12-13.md`); not yet tested whether 10 changes a TESS or ground fit |
| host star | 5% on temperature, radius and log g | the archive's errors |

**Next, in order:** finish ADR 0020's checks; the archive review (the upper-limit flag, missing errors, other
archives); stage 1; the inclination and a priors. **After the archive and prior work** (the owner, 2026-12-11):
support for Kepler, K2 and CHEOPS light curves (not started, no ADR yet; it belongs to stage 5, all data
automatically).

**Planned (2026-12-13):** ADR 0030 (the limits on the detrending coefficients: the baseline shows coefficients at the +-1000 limit in 4 of 13 TESS runs) and ADR 0031 (a four-week test campaign over every recent feature) are written as future plans; neither is started.

**TESS improvements, now that parity no longer binds (the owner, 2026-12-11; the parity tests were removed
2026-12-13).** None is started; each needs an ADR and a version bump, and the planned end state is one pipeline
(ADR 0029: `TessRetrieval` folded into `MultiRetrieval`).

| Change | Why | Done when |
|---|---|---|
| Apply the eccentricity rule (ADR 0020) to TESS-only fits | A transit cannot measure `e` whichever telescope saw it | The TESS fits of the tuning set stay within their errors or move towards the published values |
| Fit a noise term per TESS curve (`error_scaling`; item 2.5 below) | The other paths have one; without it the TESS errors ignore extra scatter | The TESS fits keep their values within their errors, and the change in the errors is reported |
| Narrow the TESS detrending limits from +-1000 | On flux normalised to 1 the polynomial can run away into a steep line | No fit of the tuning set has a coefficient at the new limits, and none gets worse |

---

# The plan from the review of 2026-12-07

Follows `docs/review-2026-12-07.md` (read its findings F1 to F10 first). It replaces the roadmap of
2026-12-06 (`docs/roadmap-2026-12-06.md`, whose PRs 1 to 4 are done) and the plan in
`docs/future-work.md` (its open items are carried below). The status table says what has been done. Every duration is an
estimate; every compute time is from runs we measured: WASP-39 b TESS-only 49.7 min, WASP-43 b HST (three
visits) 21.8 min, HAT-P-26 b ground-only 222 min folded and 345 min `all`, the all-missions fit 167 min (folded;
`all` on 19 curves would be slower). **Fits must run one at a time**: concurrent runs interfered with each
other before. **The totals are not known until a pilot of the synthetic fits of 0.5 is timed** (see Risks).

Each item names the finding it answers and an **acceptance test written now**, before the work. A result
that does not meet it is reported as it is, not re-tuned.

## Status (2026-12-07, updated as the work goes)
| Action | State | Result |
|---|---|---|
| 1a Iraclis times against astropy | **done** | 0.00 s at mid-exposure over 75 exposures (`tests/test_real_data.py`) |
| 1b per-instrument offsets | **done, inconclusive** | WASP-39 b: JWST later than TESS by 1 to 2 minutes at 1 to 2 sigma; HAT-P-26 b: the opposite sign, with errors as large as the offsets and the TTVs of F11 (`validation/`) |
| 2 batch-consistency check | **done** | flags the saved run: a/R\* 8.7, i 17 and eccentricity 6 sigma between its batches (`firefly/alignment.py`, in `check_fold`) |
| 3 reference register | **v1 done** (75 entries from raw text, including Kreidberg 2018, Winn and the Tsiaras method); Kreidberg 2014's geometry not found in its text | three corrections to our ADRs (review F1) |
| 4 all-missions rerun | run A **done**: eccentricity fixed at 0 (one change) does **not** fix it: batches 7.06 against 11.93 in a/R\* (20 sigma). Run B (A plus the data ephemeris) **converges**: batches 12.23 and 12.45, joint a/R\* 12.29 (+0.26, -0.15) and i 87.59 (+0.19, -0.13), within about 1 sigma of the paper's. **Run C (the default pipeline, eccentricity free, data ephemeris on; 2026-12-07; one run, unseeded) did NOT converge, against the criteria written before it ran** (batches agree within 3 sigma; joint a/R\* within 2 sigma of the paper's 12.51 +- 0.07): the folded batches disagree in a/R\* (9.07 and 10.94, 3.9 sigma), inclination (84.43 and 87.02, 7.6 sigma) and eccentricity (0.50 and 0.18, 10.5 sigma), and the joint value is a/R\* 9.10 +- 0.07, i 84.58, ecc 0.49 (its prior is 0.12 +- 0.06, so the data push eccentricity out by about 6 prior sigma). **So the data ephemeris alone does not fix the default pipeline on this case; with eccentricity fixed at 0 it did (run B).** Free eccentricity matters together with the period here; whether to fix, narrow or otherwise treat the eccentricity prior in multi-mission fits is the project owner's decision (ADR 0014). **Repeats (overnight 2026-12-08): B2 converged again (a/R\* 12.22) and C2 failed again in the same place (a/R\* 9.30, ecc 0.50, batches 3.2, 6.2 and 6.1 sigma apart): with two runs each the contrast is repeatable and the C solution is a reproducible degenerate mode, not noise.** **Next**: a **repeat of run A** (not run: the budget ran out) (if it fails again and B converges again the contrast is real; one run each cannot say). **A2 (2026-12-10) failed again (a/R\* 9.75): A fails 2 of 2, B converges 2 of 2, so the fit needs the data ephemeris and a fixed eccentricity; the owner chose the rule of ADR 0020.** The single-batch, `all` and no-HST ablations drop in priority, they are not cancelled | the batch and shift checks worked inside the run |
| 5 variance study | **first part done 2026-12-11**, four runs each (`validation/overnight/variance_2026-12-11.md`): WASP-39 b TESS geometry is stable (scatter 0.2 of the error), P not (0.87); WASP-43 b HST a/R\* and i scatter by as much as their errors. Not done: a fifth run, HAT-P-26 b ground, the nlive ladder. **2026-12-11, after the folding fix (ADR 0022; four and two new runs):** WASP-39 b TESS scatter over error P 0.45, a/R\* 0.17, i 0.17, Rp/R\* 0.25 (all pass); WASP-43 b HST P 0.15, Rp/R\* 0.34 (pass), a/R\* 0.52 and i 0.52 (a narrow fail, from two runs), and their means moved by 3 times the old scatter, toward the published values. First finding: HAT-P-26 b all missions with identical inputs gave a/R\* 12.29, 12.22, 11.77 and 12.28; the cause is the folding of the single NIRISS visit, confirmed by pinning P (two runs: a/R\* 12.56 and 12.53, ADR 0014). **Next: a real fix**, with its own ADR | |

## The first five actions (cheap and decisive first)
1. **Check Iraclis' BJD_TDB against astropy** (1.2a, minutes) and **measure each instrument's timing
   offset with `fit_midtime`** on the curves we have (1.2b, an afternoon).
2. **Write the batch-consistency check** (0.1) and run it on the saved all-missions fit: it must flag the 8
   sigma disagreement between its folded batches.
3. **Read the primary papers and build the reference register** (0.2).
4. **Rerun the all-missions fit with 0.17**, with the confounds removed and **eccentricity fixed at 0 as
   the paper does** (1.1; a pre-written priors file may do this without code, to be tested first), then as a
   single batch and as `all` (one run at a time; `all` alone will take well over 6 h).
5. **Start the variance study** (0.4, about 28 h of compute) so every later claim has an error bar.

## Phase 0: know what we have
| # | Work | Answers | Acceptance test |
|---|---|---|---|
| 0.1 | **A diagnostics report in every run**, written to the run folder and printed: the data ephemeris (0015); each filter's folded shift (0015); **the shared parameters of each folded batch against each other** (a/R\*, i, eccentricity, omega; flag a gap above 3 combined sigma); jitter at its limits; parameters at a prior edge or equal to their prior; beta per curve; dynesty's log-evidence error and effective sample size; nlive per free parameter. Read first how TransitFit combines the folded batches [3 days] | F2, F6, F9 | Run on the saved all-missions fit it flags the batch gap (a/R\* 7.06 against 11.14, eccentricity 0.45 against 0.11, about 8 sigma in a/R\*) and the three late filters. **Expected warnings that are not failures are listed, not hidden**: on the WASP-39 b TESS fit with 0.17, the 3.5 sigma disagreement between the data and archive periods; on the WASP-39 b joint fit, NIRISS 17 +- 2 s as information. Anything else on those two is a failure of the report |
| 0.2 | **A reference register** (`docs/reference-values.csv`): every number a test or an ADR compares with, with value, error, source, page or equation and a tag: *raw text read this session* (new), `[R]`, `[A]`, `[D]`, `[N]` (the existing tags). Get raw text with `curl` from arXiv or ar5iv HTML, not a summarising tool (CLAUDE.md says why), and never with `-k`. Read Hayes (Eq. 29, Table 6, WASP-96 b), both A-thano Eq. 3, Maciejewski, Carter, Feinstein, Kreidberg, Tsiaras, Winn. Papers that cannot be read are listed, for you to supply. Tests load their constants from the register [1 to 2 days] | F1 | A test fails if a constant from a paper is not in the register; none is left tagged as summary-read; the unreadable ones are named |
| 0.3 | **Pre-registered thresholds**: for each chosen threshold of F6 (3 curves, 3 sigma, 60 s, 25, 5x, 4 sigma, 30 points, 10 minutes, the scan width), say what it protects against and the false-alarm and miss rates we accept. The values come from 0.5 | F6 | A table in the register with the rate for each threshold |
| 0.4 | **Run-to-run variance**, one run at a time: WASP-39 b TESS, HAT-P-26 b ground and WASP-43 b HST, five runs each (about 25 h); nlive 200, 400, 800 and 1600 on WASP-39 b TESS (about 3 h) [about 28 h of compute] | F2 | For each parameter, the scatter across runs is at most half its reported error, or the reported errors are shown to be too small and by how much |
| 0.5 | **Injection and recovery, in two tiers.** *Tier A* (cheap, no TransitFit): the `data_ephemeris` and `fit_midtime` code on thousands of synthetic curve sets, with the archive period right and wrong by 1, 3 and 10 sigma, flat curves, partial transits and red noise: false-alarm and miss rates of every threshold, and the period benefit of 0015. *Tier B* (real `firefly()`): about 10 realisations for each of 3 period offsets with `data_ephemeris` on and off, for a TESS-like and a ground-like case, that is about 120 fits. **At the 50 to 222 min of our real fits that would be 100 to 440 hours, so Tier B uses a deliberately small synthetic configuration (few curves, a cheap geometry), timed in a pilot of one fit before the set is fixed.** **Harness**: use a real planet name, so the archive supplies priors, generate curves at its archive geometry with the injected truth perturbed by k sigma, and feed them through `mission='external'` as BJD_TDB csv files (no MAST) [1 week] | F3, F6, F7 | Tier A: the false-alarm and miss rates in 0.3. Tier B: bias under 0.5 sigma and 68% coverage in 50 to 85% (**with 10 realisations the standard error on coverage is about 15%, so Tier B can only rule out gross failure; say so beside each number**), and a measured benefit of 0015 at 3 and 10 sigma |
| 0.6 | **A validation table** (`docs/validation.md`) written by a script that runs each benchmark and records value, tolerance, commit, date and time, with tolerances fixed in advance: WASP-39 b TESS, NIRISS and joint; WASP-43 b TESS; HAT-P-26 b ground; WASP-43 b HST (**expected to fail until 1.3**, and marked so); the all-missions fit (expected to fail until 1.1) [2 days plus compute] | F4, F8 | A rerun reproduces the table within its tolerances; each row says independent data or regression |

## Phase 1: fix what is open (each starts from a measurement)
| # | Work | Answers | Acceptance test |
|---|---|---|---|
| 1.1 | **Settle the all-missions fit.** Rerun HAT-P-26 b with 0.17, with the confounds removed: the real upstream primed Sloan and Cousins profiles that ADR 0009 used, and the full SPEARNET table if it can be fetched (the file on the journal site, `docs/roadmap-2026-12-06.md`), not every 8th row. **Planet choice**: HAT-P-26 b has a claimed TTV of 1.98 +- 0.05 minutes and a linear-ephemeris chi-squared of 55 (F11), which a shared ephemeris cannot follow, so a clean result here is not guaranteed even if everything else is right; a planet without TTVs should be added before the conclusion is drawn. **Fix eccentricity at 0, as the paper does** (see F9: the grazing batch had 0.45); a priors file written before the run is kept by `priors(save=True)` (checked 2026-12-07 with a two-row file; the way to use it is to let Firefly write the default file once, edit `ecc` and `w` to fixed, and rerun), so this may need no code; **it has not been checked through a full run**, and if it fails a priors-override argument is a gap that blocks 1.1 and 1.5. Then ablate: one batch (`max_batch_parameters` above the number of parameters); `all`; without HST; without the ground curves; limb-darkening inflation 1. The test is the paper's geometry, a/R\* 12.51 +- 0.07 and i 87.82 +- 0.05 (read through a summarising tool; reread in 0.2) with ADR 0009's eccentricity caveat, and not only the loose per-filter fits. **Written beforehand:** if fixing eccentricity at 0 fixes it, the cause is the free eccentricity; if one batch fixes it, the cause is TransitFit's batching; if only removing HST fixes it, the cause is the HST filter in the fold; if only `all` fixes it, the cause is folded mode with many filters; if none does, the data ephemeris and the placeholder bands are the suspects [six or more runs, `all` alone well over 6 h; 1 day to set up] | F9, 0014 | The shared a/R\* is within 2 sigma of the paper's and of each filter fitted alone, or the cause is named from the ablations and fixed |
| 1.2 | **Cross-instrument timing audit.** (a) Convert the MAST header times of `iccz30` to BJD_TDB with astropy and compare with Iraclis, **after fixing the convention**: read `EXPSTART`, `EXPEND` and `EXPTIME` from the FITS headers and derive the expected start-to-middle offset from them, so that a start-against-middle mismatch is told apart from a real disagreement. (b) Per curve, with `fit_midtime`, compare each instrument's mid-times with a linear fit to the others', on WASP-39 b, WASP-43 b and HAT-P-26 b (no folded model, no full fit). (c) Find what the STScI documentation says about JWST time stamps. (d) Only then decide whether an optional per-instrument offset parameter is needed [3 days] | F5, 0005 | (a) agree within 2 s; (b) the offsets are consistent across planets or shown to be fits of noise; (c) a cited statement; (d) a decision in an ADR |
| 1.3 | **HST: explain the geometry.** The paper's six transits are three primary transits and three phase curves (read from its text); fit those six, then the paper's suggested causes one at a time (a model without the v2 term; only Rp/R* and a linear limb darkening free; P fixed; i, a and t0 from a white-light fit). The SPEARNET WASP-43 b paper (arXiv:2604.05907, Table 5) gives a/R\* 4.896 +- 0.005 and i 82.35 +- 0.02 for HST, so our 4.53 is low against both papers; compare the Iraclis white-light curve with the published one of Kreidberg et al.; fit with and without the two phase-curve visits; fix the scan offset when every exposure is forward; test the 0.2% error scaling; limb darkening per filter [1 to 2 weeks] | 0011, 0012 | a/R\* and i agree with the paper's Table 6 within 2 sigma of the combined errors, or the difference is traced to a named cause |
| 1.4 | **Folded or not.** Measure `all` against `folded` on the joint cases we have, **including the TESS-heavy ones** (WASP-39 b with 8 curves, WASP-43 b with 14 curves), because ADR 0010 warned `all` may be impractical there; run `fitting_mode='auto'` once. If the cost is acceptable make `all` the default for several filters and keep `folded` for one [2 days plus compute] | 0010, 0015 | `all` gives the right geometry on every saved case where `folded` failed, at a stated cost; `auto` behaves as documented |
| 1.5 | **Prior influence**: the effect of fixing `ecc` and `w`, tightening the inclination prior and of the limb-darkening coupling on three planets, with the prior-edge flags of 0.1 [3 days] | F7 | A table of how much each prior moves each result |
| 1.6 | **Documents**: regenerate the WASP-43 b report with the current code (**needs your decision**: refit all three modes, which changes the numbers the text quotes), refresh the pass criteria in CLAUDE.md, run examples 01 to 04 and 07 and record their numbers, wire the real profiles into examples 05, 07 and 08 [3 days plus compute] | F8 | Each example and report number is traceable to a dated run |

## Phase 2: features, each after the Phase 0 and 1 items it depends on
| # | Feature | Why | Acceptance test |
|---|---|---|---|
| 2.1 | **Ephemeris models**: linear and quadratic, TTV statistics (BIC), orbital decay (`fit_ttv_taylor`); the estimator of 0015 gets a quadratic option and flags a poor linear fit. **First**: find where the SPEARNET WASP-43 b tables are (never fetched); the planet used for a decay test (WASP-12 b is from memory) is to be sourced | A linear period is wrong for decaying or timing-varying planets; this is the old capstone | Recover an injected decay and an injected TTV; **reproduce the 188 mid-time WASP-43 b analysis of A-thano et al.** once its tables are found |
| 2.2 | **Ground data properly**: UTC to BJD_TDB with the observatory, per-telescope detrending of raw curves, more filter profiles (the Sloan and Cousins ones already exist upstream) | UTC against TDB is about 69 s, more than a timing error | Our conversion agrees with published times on one planet to the paper's stated precision |
| 2.3 | **Spectroscopic light curves** (HST bins, then JWST) and a transmission spectrum. Needs 1.3 and 0.4 first | The product people want | Our WASP-43 b WFC3 spectrum agrees with Kreidberg et al.; our WASP-39 b NIRISS spectrum with Feinstein et al. |
| 2.4 | **Red noise in the fit** (time-averaging inflation or a Gaussian process) | beta is reported but not used | Injected red noise is recovered with the coverage 0.5 measured for white noise |
| 2.5 | `error_scaling` for the TESS path (from `future-work.md` item 6) | A jitter term per curve is used everywhere else | The TESS fits of 0.6 keep their values within their errors |
| 2.6 | Other HST modes and JWST products | Coverage | Each against a published reduction |

Dropped, on purpose: a quality gate on white-light products (`future-work.md` item 5; no published
criterion, ADR 0005); fixing the sampler's seed (TransitFit has no `rstate`; the variance study of 0.4
gives the scatter we need); an automatic rerun when `check_fold` fires (hours, and it hides the failure).

## Phase 3: engineering that protects the science
What happens when the pinned TransitFit commit must move (its compatibility test, 5 tests, is the only
guard); Python 3.12; the Iraclis licence; golden dated outputs (parity was retired on 2026-12-13); every fixture labelled independent or regression in the register;
which tests need the network.

## How decisions are made from now on
The ADR template (`docs/adr/template.md`) now asks for, **before the work**: an acceptance test with
numbers, the sources read (with page or equation) and not read, what would make it wrong and the test for
that, and whether each verification is independent data or regression.

## Risks
- **Data access**: SPEARNET data for WASP-43 b and WASP-11 b is "in the online journal"; its file names are
  not known (`docs/roadmap-2026-12-06.md`).
- **Compute**: the variance study alone is about 28 h and the 1.1 ablations take many hours more (`all` on 19 curves
  is slower than the 167 min folded run); Tier B of 0.5 cannot be sized until its pilot is timed. Phase 0 and 1
  together are on the order of a hundred hours of fits, one at a time, and this figure is a guess.
- **Iraclis**: an unresolved licence and an unverified reduction (1.2a, 1.3).
