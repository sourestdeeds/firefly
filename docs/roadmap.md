# Roadmap

The one plan. Rewritten 2026-12-15 (main 0.28.3). The ADRs in `docs/adr/` say how each piece is built and why; this
file says what is done, what is next and what is still open. The earlier plans (the roadmap of 2026-12-06,
`docs/future-work.md` and the rewrite plan) were removed on 2026-12-15: their open items are in "Carried over"
below, and git history has the rest. `docs/review-2026-12-07.md` is the evidence audit of ADRs 0001 to 0015 that
the 2026-12-07 plan was written from; it is a review, not a plan.

## The goal (owner, 2026-12-10)

Choosing a planet is all a user has to do; Firefly does the rest, accurately, checked against published papers,
with priors chosen from what fitting other planets has taught us. Judge every change by whether
`firefly('<planet>')`, with nothing hand-edited, gets closer to published values.

## Where we are (2026-12-15)

**Built and merged.** Missions: TESS, JWST white-light curves, HST WFC3 G141 found, reduced (Iraclis, in process)
and cached by `mission='hst'` (ADR 0032), Kepler, K2 and CHEOPS with exposure smearing (0028; K2 is experimental),
and the user's own curves (0009). Defaults chosen by rule and printed: the ephemeris from ExoClock when its guard
allows (0025) and otherwise from the data (0015), the eccentricity (0020, 0024), folding only when a filter can
measure the period (0010) with the fork's joint ephemeris (0022), and a batch-consistency check after a folded fit
(0016). Measurement: a scoreboard of 14 planets with a held-out set and a comparison tool (0023).

**Update 2026-12-21 (TESS against the other missions).** `TessRetrieval` is gone: every mission choice runs through `MultiRetrieval`
(ADR 0029 step 5, 0.36.0, shown by the harness and one real fit to change nothing), so TESS alone is the one-mission case and what still
sets it apart is a short list of branches (`self.as_before`), each waiting for a decision on evidence. **The open TESS failures, in the order
that moves `firefly('<planet>')` towards the published values:** (1) bright stars whose fit finds no transit (KELT-11 b, WASP-127 b) or the
wrong geometry (55 Cnc e, a/R\* 2.7 against 3.52): ADR 0047 showed that a bound on each curve's level
rescues KELT-11 b and WASP-127 b when the detrending limits follow the star's flux (four runs of four), and that B5 failed because its limits were +-1; it is `level_bound` since 0.44.0, and the default since
0.66.0 (ADR 0055). 55 Cnc e's geometry stays wrong whatever the convention; (2) HD 3167 b, whose "two modes" are one posterior and TransitFit's highest-likelihood sample falling anywhere along it (ADR 0063); (3) the errors, since no TESS
fit has a jitter term. **Making TESS match the other missions' detrending limits is not itself an improvement**: B5 changed them (with the
normalisation) and the fits did not get better; WASP-18 b, WASP-39 b and WASP-43 b did not move beyond scatter. What failed in B5 was the +-1 limits (ADR 0047).

**What cannot yet be said.** Most planets have one unseeded run, so how often `firefly('<planet>')` is right is
unknown. `mission` still defaults to `'tess'`: using other missions needs the user to ask. Known gaps, each with its
ADR: no real multi-mission fit of an upper-limit-eccentricity planet (0024); HAT-P-26 b's inclination came out
86.82899 and 86.82882 in two runs with different other parameters, unexplained (0025); WASP-43 b's HST a/R\* is
about 3 sigma from the paper's (0011, 0025); K2 never fitted on a real planet and the CHEOPS roll-angle masking
undecided (0028); HST visit selection with the ExoClock ephemeris untested (0032). **Also found (2026-12-16): 847 of the 5,169 NASA planets with an ephemeris (16%) lack an inclination, a semi-major axis or a radius, so `firefly('<planet>')` stopped at the priors prompt for them; since 0.30.0 a and the inclination are derived when the archive lacks them (ADR 0035; the planets with derived priors have not been fitted yet).** **Newly found (2026-12-16, ADR 0031): every run that fits no transit (55 Cnc e, KELT-11 b, WASP-127 b) has many curves normalised to the wrong level in the first stage, and no run with a transit has any; the wrong level is a flat fitted model, which is a fitted geometry that misses the star (b > 1 + Rp/R*: 19 of 19 runs, 0 of 59 others), but why the sampler ends there is still unknown (ADR 0031, 2026-12-17); it comes before the prior work of ADR 0026; a warning for it exists since 0.29.0 (ADR 0034).**

### The loop
Every improvement goes round this once. It is deliberately slow to accept a change.

1. **Score.** Fit every benchmark planet with `firefly('<planet>', ...)` and nothing hand-edited, at least
   twice each. For a/R\*, i, Rp/R\* and P record the distance from the published value in combined sigma, the
   run-to-run scatter, and whether the run's own checks fired (batches, fold, jitter at a limit).
2. **Take the worst failure** and find its cause by changing one thing at a time.
3. **Propose one general rule**, with an ADR: what the papers say, and an acceptance test written first.
   A rule is about a kind of planet or data, never a patch for one name.
4. **Check it without real data** where possible: inject known values and see that they come back with
   honest errors.
5. **Re-score the tuning planets, then the held-out planets.** Accept only if the tuning set improves and no
   held-out planet gets worse.
6. **Record** the score with the commit, so the next round has something to beat.

### Rules that keep it honest
- **Tune and test on different planets.** WASP-39 b, WASP-43 b and HAT-P-26 b have shaped the code, so they
  are the tuning set. The held-out set is written down before it is fitted (ADR 0023).
- **Learn rules from populations, never a planet's own earlier fit.** The SPEARNET tables are Firefly's own
  output, and using their eccentricity errors as measurements would have been circular (ADR 0020).
- **Compare with independent data.** A published value from other data, or a different kind of observation.
- **Every default prints what it chose and why**, and can be overridden. "Done for you" must not mean hidden.
- **Score with b, not only sigma.** Wide errors make a fit with no transit look good; a fit flagged `NO TRANSIT`
  or grazing counts as a failure whatever its distance in sigma (ADR 0031).

### Stages
Each stage ends with a measurable statement. The numbers are proposals for the owner to change.

| Stage | Work | Done when | State |
|---|---|---|---|
| 1. A scoreboard | The tuning set scripted and scored, run-to-run scatter measured, a held-out set of about 10 planets chosen in advance | One command produces the table; we know the scatter of every number in it | **Table done** (ADR 0023, 14 planets, one baseline run each); **scatter measured for four planets** (test C, 2026-12-16, four runs each; `validation/scoreboard/test_c_2026-12-15.txt`): the sd over the reported error is 0.2 for WASP-39 b, 0.3 to 0.5 for KOI-94 d, 0.65 to 0.73 for GJ 436 b's a/R\* and i (over the 0.5 criterion) and 0.6 to 1.1 for 55 Cnc e, whose four runs are all non-transits; the other ten scoreboard planets have one run |
| 2. Priors that come from measurements | Replace each arbitrary width with a rule, one ADR each, worst first (table below) | Every prior's width traces to a published error or a stated population rule; no tuning planet gets worse | **In progress**: eccentricity, archives, ephemeris done; inclination, a, detrending limits and the limb-darkening multiplier proposed or untested |
| 3. A fit that judges itself | The diagnostics report in every run, calibrated thresholds, a plain verdict: trust, caution or do not use, with the reason | On injected failures it says "do not use" at the false-alarm and miss rates fixed in advance | **Partly**: the batch and fold checks warn (0010, 0016), and since 0.29.0 so does a check for curves at the wrong flux level (0034; agreed with the no-transit flag in 48 of 48 saved runs, in-sample; its out-of-sample test is the remaining six planets of test A). No single verdict, no calibrated thresholds |
| 4. A fit that repairs itself | When a check fails, one automatic, announced retry chosen by the cause | Fewer held-out failures than stage 3, with no silent change of any setting | **Not started** beyond ADR 0010's switch to `all` before the fit |
| 5. All the data without asking | Find every usable observation for the planet and choose the settings | `firefly('<planet>')` alone uses them; on the held-out set at least 9 of 10 agree with published a/R\*, i and Rp/R\* within 2 sigma | **Missions built** (TESS, JWST, HST, Kepler, K2, CHEOPS); choosing them automatically **not started** |

### Priors still to be justified
What `PriorBuilder` and `FitConfig` do today.

| Prior | Today | State |
|---|---|---|
| e, omega | fixed circular in multi-mission fits unless the archive detects an eccentricity (ADR 0020, 0024) | **done for multi-mission fits**; TESS-only still takes the archive value (see TESS improvements) |
| inclination | Gaussian, 20% of the value by default; `inclination_prior='scatter'` uses three archive errors with a floor | ADR 0026, proposed; the switch has been tested on one planet (55 Cnc e) |
| a | Gaussian, 20% of the value (`a_prior_width`) | **ADR 0027 (proposed): no change.** The density gives what the archive's a already carries |
| Rp/R\* | uniform, 0.5 to 1.5 times | probably adequate; check on grazing orbits |
| P, t0 | ExoClock when its guard allows (0025), else measured from the data (0015), else P x 1e-3 or the archive error | 14-planet refit passed (0025); the mid-time errors came out up to 2.5 times too small (`validation/`), not yet calibrated |
| limb darkening | LDTk, uncertainty times 10 for JWST and HST | the TransitFit paper used 10 for all five of its systems, TESS and ground included; not yet tested whether 10 changes a TESS or ground fit (campaign test H, `docs/literature-notes-2026-12-13.md`) |
| detrending limits | TESS alone: 1000 e-/s as a share of the star's flux, on curves divided by their median (0.66.0); [-1, 1] otherwise | Settled for TESS alone by ADR 0055. The other missions' [-1, 1] was tried for TESS and cost two planets their transit (ADR 0047); for the other missions limits of their own are an option (ADR 0062). Open: WASP-18 b's coefficients at the limit |
| host star | 5% on temperature, radius and log g | the archive's errors |

## Next, in order

0. **`level_bound=0.05` is the default for TESS alone: done (ADR 0055, 0.66.0, 2026-12-24).** Ten of eleven planets pass, WASP-18 b with all its transits among them; KOI-94 d missed by 1.03 to 1 and passed when repeated (+0.11), so the result is mixed; the owner chose the default. That settles ADR 0030's convention for TESS. 55 Cnc e's geometry and HD 3167 b's modes are not settled by it. Open: whether 1000 e-/s is too narrow for WASP-18 b, where a tenth of the coefficients are at the limit.

0b. **A prior on a/R\* from the star: done, an option** (ADR 0051, 2026-12-22). It harms none of four planets that were right, does not make HD 3167 b reliable (two of three) and is rejected by the light curve of 55 Cnc e (3.1 widths), so it is not the default.

0i. **Radii that no atmosphere can explain (the owner's question, 2026-12-24; `docs/atmosphere-research.md`).** Rp/R\* can differ between filters by a few scale heights and no more. In a first look nine of 134 filters of saved joint fits are over 5 scale heights from the others: a bad curve, three fits with a wrong a/R\*, and one or two that may be false alarms. So are two radii of Janiak et al. for HAT-P-36 b (28 and 33). A check for fits of two or more filters, with a line in the timing warning on how far an uneven atmosphere can move a mid-time. **Built as a warning on trial (0.69.0, ADR 0079)**: its first test was not met, and it does not find a wrong a/R\* reliably. The trial ends at 30 fits of two filters or more (`validation/atmosphere/monitor.py`).
0j. **Bad points in JWST and CHEOPS curves (the owner's question on radio astronomy, 2026-12-24; `docs/radio-astronomy-research.md`).** A quarter of the points of WASP-39 b's PRISM curve lie far below their neighbours, and without them its depth agrees much better with the other instruments; a handful in KELT-11 b's CHEOPS visit raise its error. TESS has no such points. A step before the fit that finds them, leaves out a few and warns of many. **Built in part (0.70.0, ADR 0080):** the points are reported, many are a warning, and they are left out only with `remove_outliers=True`, since three tests did not show that it helps in general; TESS gains nothing. After it, noise that is correlated in time (20 minute means of JWST curves scatter 1.4 to 4 times more than white noise), was tried and not shipped (ADR 0081, on the branch `feat/correlated-noise`): on 60 fresh trials with real noise the errors of the mid-time are right and those of Rp/R\* are still too small.

0h. **The star from Gaia (the owner, 2026-12-23; two of three parts answered).** Many of the failures left after ADR 0055 are shallow transits whose light curve cannot tell a/R\* from the inclination (HD 3167 b, 55 Cnc e), so they need something from outside the light curve. Three parts, each decided by itself:
   - **a/R\* from one uniform set of stars: done, nothing to build (ADR 0074, 2026-12-24).** TIC v8 and Gaia DR3 are typically 7.7 and 7.8% from the published a/R\*, the archive's own values 5.4 and 5.6% for the same planets.
   - **Asteroseismic densities** where they exist: the predictor that ADR 0027 names as not tested. Only for few stars, and no longer needed as a test of the first part.
   - **Light of neighbours: done, nothing to build (ADR 0072, 2026-12-24).** Han et al. 2025 (arXiv:2506.19985) find radius ratios that rest on TESS 6.1% too small and suspect neighbouring stars. Their offset is as large (6.2 +- 0.5%) for the 111 planets with under 2% of other light, so known neighbours are not the cause. **Nor are Firefly's own radii from TESS low (ADR 0073):** -0.7 +- 0.6% against papers from before TESS, for 21 planets.

   Later, if these help: rotation and activity of the star (the choice of detrending), and mass and radius relations as warnings only, never as priors, since they would pull an unusual planet towards the average.

0g. **Independent checks of the priors and the result** (ADR 0071, the owner, 2026-12-23, from Janiak et al. 2026): the duration of the transit from the data, the archive and the fit first; then a/R\* from the star; then `velocities()` for eccentric planets, with `cross_check=True`. **Built, 0.61.0.** Open: `velocities()` gives HAT-P-2 b a wrong omega (the offset for each night, ADR 0067), and so a false alarm; limb darkening and the fast fit as checks were not built.
0f. **A queue of planets (ADR 0069, the owner, 2026-12-23).** `Queue` fits several planets one after another, each with its own settings, and goes on where it was stopped (0.55.0). Planets can share the cores with `share=True` (0.56.0), which saved 19% on six planets where 20% was asked, and is the default since 0.62.0 by the owner's choice. Each queue has a folder of its own, and a second Ctrl-C leaves no planet behind (0.57.0). About a third of the machine is idle during our fits, over half for planets of few batches, and more batches side by side get 1.6 times more done than more cores for one.

0d. **Report the middle of the posterior: done (0.52.0, ADR 0065).** Left open: the verdict still reads `Best`, whose thresholds were chosen on it, and the second stage is detrended with the first's.

0e. **Eccentric planets (ADR 0064).** A TESS-only fit takes every orbit as a circle, which puts a/R\* off by over 3% for 189 planets of the archive and by over 20% for 83, with nothing in the light curve to show it. Since 0.59.0 the archive's `e` and w are used where they are significant: a circle is fitted and converted, and HAT-P-2 b, HD 17156 b and HD 118203 b come out within 0.7 combined errors of the published a/R\* (ADR 0066).
   **The public velocities fitted by themselves: done** (`velocities()`, 0.53.0, ADR 0067): K, `e`, w, gravity, mass; no circular planet of 14 was called eccentric, K agreed for 19 of 19, `e` was 4 errors off for one of four (WASP-14 b, not explained). Their use in a transit fit is open: it needs test B of ADR 0064, and errors on `e` that can be trusted.

0c. **White-light curves of our own from the JWST spectra: done** (0.58.0, ADR 0061; the owner, 2026-12-22). NRS1 is summed from the spectra without its bad channels, so G395M is fitted for the first time (24 of 24 observations read) and G395H from both detectors. Still open: whether NRS1 needs more than a polynomial baseline, PRISM (its test failed, for outliers in MAST's curve) and MIRI. It is the first step of a transmission spectrum (2.3 below).

   **For the other missions** the option is built and off since 0.51.0 (ADR 0062). Its runs are listed there, the eight simulated PLATO planets first; they also decide whether a failed fit of another mission is repaired with it (ADR 0057).
   **Found on the way and fixed (0.52.1, ADR 0028 amended):** batman's sub-exposures were spread over a little more than the exposure, for Kepler and K2 too.

1. **The test campaign (ADR 0031, proposed).** A: the TESS regression battery against the frozen baseline. B: the
   mission matrix, each mode on a planet that has the data (HAT-P-26 b with all missions, a Kepler, a CHEOPS and a
   joint TESS and JWST planet, K2). C: run-to-run scatter, four runs each, the number every "no worse than the
   scatter" rule needs. D: failure injection. E: a clean install. F: the terminal. G: physics cross-checks.
   H: the limb-darkening multiplier. J: comparison with published fits whose data and priors are known (the addendum to
   ADR 0031: Carter et al.'s released curves, priors and posteriors for WASP-39 b are the first target). Bugs go in their own `fix:` branches. Done: the code review of main
   (PRs #59 to #61), a faster test suite (a `slow` marker; see CLAUDE.md), and test C (16 runs, 2026-12-15 to 16: the result is in
   ADR 0031). Next: A and B, then the 55 Cnc e and KOI-94 d findings.
2. **A survey of how published transit fits choose their priors** (the owner, 2026-12-15; reading, needs no compute, so
   it can run beside the campaign). For each prior in the table above (a/R\*, i, e and omega, Rp/R\*, P and t0,
   limb darkening, detrending and its limits, error inflation, the host star): what each paper does, in what form
   (uniform, Gaussian, fixed), how wide, and what it says the width comes from. SPEARNET and TransitFit papers first
   (Hayes et al. arXiv:2103.12139 and the three A-thano et al. papers, of which only the data statements and some
   tables have been read), then the JWST and HST papers of `docs/jwst-fitting-research.md`, then a sample of other
   transit-fitting papers chosen by rule and written down before reading. The result is a table in `docs/` with each
   entry tagged as read from the paper's text or not read (CLAUDE.md, "Literature handling"), and it is the evidence
   the stage 2 rule ADRs cite: a rule with no published practice behind it is labelled so. Done when every row of the
   prior table has at least the TransitFit-paper practice and three other papers, or a statement of why it has not.
   Every paper read goes into `docs/literature.md`, the index (CLAUDE.md, "Starting a new feature").
   **First pass done 2026-12-15** (`docs/priors-in-the-literature.md`): the TransitFit paper, the three SPEARNET papers,
   the five JWST WASP-39 b papers and six discovery and follow-up papers, fifteen in all, about three planets. What it
   found: every fit read fixes e at 0; SPEARNET's inclination priors are far narrower than Firefly's and centred on the
   discovery paper; the JWST groups chose wide priors on purpose; no paper derives a width from a rule. **Still to do:** papers
   chosen by an independent rule, and the Ahrer et al. prior tables.
3. **Decide the proposed ADRs the campaign feeds**: 0026 (inclination width), 0027, 0030 (detrending limits), 0018
   (console summaries), 0029 (one pipeline).
4. **TESS improvements, now that parity no longer binds** (the owner, 2026-12-11). Each needs an ADR and a
   version bump; the planned end state is one pipeline (ADR 0029).

   | Change | Why | Done when |
   |---|---|---|
   | Apply the eccentricity rule (ADR 0020) to TESS-only fits (**done as a circular orbit for every TESS-only planet, ADR 0039, 0.34.0, 2026-12-19**; the 2.45 rule itself would not have touched WASP-12 b or WASP-121 b) | A transit cannot measure `e` whichever telescope saw it | The TESS fits of the tuning set stay within their errors or move towards the published values |
   | Fit a noise term per TESS curve (`error_scaling`; item 2.5 below) | The other paths have one; without it the TESS errors ignore extra scatter | The TESS fits keep their values within their errors, and the change in the errors is reported. **One planet read (55 Cnc e, B5 with a jitter term, ADR 0040, 2026-12-20): the geometry did not move (0.4 sigma) and the errors grew 1.5 times, at 1.3 times the sampling time. Three planets that were right (WASP-39 b, WASP-43 b, WASP-4 b, ADR 0047, 2026-12-22): values within 0.7 sigma and errors 0.96 to 1.02 times the control's. Done; no reason to adopt it was shown** |
   | Narrow the TESS detrending limits from +-1000 (ADR 0030) | On flux normalised to 1 the polynomial can run away into a steep line | No fit of the tuning set has a coefficient at the new limits, and none gets worse. **Arm B alone was never run; B5 (arm B with a per-curve bound and +-1) was not better than D5 and failed on KELT-11 b and WASP-127 b; ADR 0047 showed that the +-1 limits were the cause. Limits that follow the star's flux come with `level_bound` (ADR 0055)** |
| Bound each curve's normalisation constant (ADR 0040) | The constant's uniform prior lets a flat model score better than a transit for precise photometry, so bright stars fit no transit | The global +-5% bound (D5) rescued 55 Cnc e, KELT-11 b and WASP-127 b but costs time (55 Cnc e 59 min against 22) and leaves 55 Cnc e's geometry and HD 3167 b's modes wrong; the per-curve version is `level_bound` (0.44.0, ADR 0055). **Off by default until its pairs are read** |
| Use the same limb-darkening multiplier as the other missions (TESS alone ignores it; JWST and HST use 10) | The TransitFit paper used 10 for all five of its systems, TESS and ground-based included; Firefly's 10 for JWST and HST only is its own choice, so neither value has published support for TESS | Test C/H of ADR 0031 (the multiplier) on the tuning set, with the change in the errors reported. **Not run** |
| Wait for the user's edits to the priors in every mission choice | A multi-mission run ignored `auto=False` | **Done 2026-12-21 (ADR 0052, 0.40.0; the argument is now `edit_priors=True`)** |
   | Limit the per-epoch window of short-period planets (found 2026-12-17, ADR 0031) | The default window (+-6 transit durations) is a whole orbit for WASP-18 b and 55 Cnc e (0.8 of one for WASP-4 b, 0.7 for WASP-43 b): the curve holds the secondary eclipse and the phase curve, which a quadratic cannot follow. For WASP-18 b that biases Rp/R* high by 1.8% (0.0992; 0.0974 to 0.0975 with a window of +-0.15 phase, consensus 0.0972), a/R* low and the inclination low, with errors 30 sigma too small; for WASP-43 b and WASP-4 b the window changes nothing | **Done 2026-12-18 (ADR 0037, 0.32.0):** WASP-18 b's Rp/R* 0.0992 to 0.0975, a/R* 3.49 and i 84.1 are inside the published spread (beta 7.9 to 1.4) in a real fit; WASP-43 b moved 0.4 sigma; the other planets were checked offline only. **Out-of-sample (Rounds 5 and 6, 2026-12-19):** four planets fitted for real, no harm on any, no benefit on any (WASP-12 b worse, WASP-121 b and WASP-19 b unchanged); the owner kept the default, the 0.15 resting on one planet |
5. **Then stages 3 to 5**, and the carried-over items below that the campaign shows to matter.
6. **PARKED for future work (owner, 2026-12-19): ground-based survey photometry as missions: SuperWASP, HATNet and KELT** (the owner, 2026-12-19: "support for using ground based missions like WASP and HATNet ... we would have to check if there is an easy way for us to get the data"). Today ground data come in only through `external_curves` (ADR 0009: the user supplies reduced curves in BJD_TDB). What the first look found (2026-12-19; the NASA Exoplanet Archive's own documentation pages, a TAP query of its catalogue of tables, no light curve downloaded yet, no paper read for this item):
   - **Where the data are.** All three are hosted by the NASA Exoplanet Archive (the same service Firefly already uses for planet parameters). *SuperWASP* (first public release, 2004 to 2008; nearly 18 million time-series files, about 17 TB; not every confirmed WASP planet is in it): a table `superwasptimeseries` is queryable through TAP (it holds one row per source and tile with position, magnitude, point count and summary statistics, **not the points**), the points themselves are files fetched by `wget` scripts (a pre-packaged script for the confirmed WASP planets, `SuperWASP_confirmed_wget.bat`, and a per-object script from the search page) in IPAC ASCII and FITS binary tables. *HATNet*: an Exoplanet Transit Survey Search application with 6047 light curves of 2656 objects from 72 fields (declination +15 to +52 degrees), identifiers like `HAT-138-0001727`, three apertures, **already detrended with external parameter decorrelation and the Trend Filtering Algorithm**; it is not in the TAP table list (the three time-series tables TAP lists are `superwasptimeseries`, `kelttimeseries` and `ukirttimeseries`), so it is reached through the web application and its scripts. *KELT* has a TAP table and a bulk script. Several HAT-P discovery papers also say their photometry is on the HATNet website and in machine-readable tables.
   - **What would make it easy:** an archive Firefly already talks to, a stable file format, a position-based search (so the planet name maps to a source by its coordinates, as it does for TESS), and for WASP a ready-made script per confirmed planet. **What would make it hard (from reading the format and from the method, not yet tested):** (1) survey photometry has far fewer points per transit and far more scatter than TESS, so TransitFit's per-epoch quadratic detrending cannot be used curve by curve: the data would have to be pre-detrended (`['off']`, ADR 0009) and fitted as folded curves, which is a new mode of use; (2) the archive's HATNet light curves went through the Trend Filtering Algorithm, which can suppress transit depth, so whether the archive's version is usable for depth is unknown (not read); (3) the time system is probably HJD in UTC, not BJD_TDB, and `ExternalMission` refuses anything else until a conversion has been checked against published times (it needs the target's coordinates and astropy); (4) magnitudes or flux, the aperture to take, and flagged points are each a choice to make and check; (5) WASP's public release ends in 2008, so for a planet like WASP-43 b the ephemeris from those data is decades old and its value is as a long-baseline timing point and a depth in a different band, not as a better light curve.
   - **What it would be worth** is an open question, not an assumption: for a hot Jupiter the transit is about 1% deep, within survey reach, and the gain is a second independent instrument and band in a joint fit (the joint-fit precedent of Carter et al., arXiv:2407.13893, used ground and space data together) and long timing baselines for the ephemeris; for a shallow planet there is no gain at all.
   - **First step, before any ADR for the mission:** a feasibility spike on three planets (WASP-43 b and WASP-18 b from SuperWASP, HAT-P-26 b from HATNet) done by hand: fetch the files, record the time system, cadence, points per transit, scatter and the apertures, fold them on the TESS ephemeris and see whether the transit is there by eye and at what depth against the published depth; no Firefly code. If the transit is recovered, the ADR proposes `mission='wasp'` and `'hatnet'` as `Mission`s that fetch through the archive and convert times, with folded, pre-detrended fitting, and says what is and is not claimed. If it is not, the roadmap records why and stops.


## After the announced release: a neural network as a second opinion (the owner, 2026-12-31)

A network which predicts the posterior of a fit from the lightcurve and the priors (neural posterior estimation). It is not to replace the sampler.

- **Trained on simulated transits put into real noise, not on Firefly's own posteriors,** which would teach it our errors, too small as they are, and are far too few.
- **Judged on the injected planets,** by how often the truth is within 1 and 2 errors, as Firefly is. Firefly's fits of real planets are a comparison.
- **First uses:** a starting prior, a flag on a fit which disagrees with it, and the order of a long queue. It needs no change to TransitFit.
- **The literature** is reviewed in [literature-review-2027-01-01-neural.md](literature-review-2027-01-01-neural.md). What is next is an ADR with its test, for a small trial on one-sector TESS data.

## Carried over from the 2026-12-07 plan and the earlier ones

The numbers are kept so that references such as "roadmap 0.5" in `validation/README.md` still resolve.
"Not checked" means the state was not looked up on 2026-12-15.

| # | Item | State |
|---|---|---|
| 0.1 | A diagnostics report in every run | **Partly**: the data ephemeris and fold shifts (0015), the batch check (0016). No single report |
| 0.2 | A reference register | **Done** (v1): `docs/reference-values.csv` |
| 0.3 | Pre-registered thresholds, with the rates accepted | **Open** |
| 0.4 | Run-to-run variance | **Partly done**: test C (ADR 0031) measured four planets with four runs each; the `nlive` ladder and HAT-P-26 b ground fits are not done |
| 0.5 | Injection and recovery | **Tier A done** (`validation/estimator_montecarlo.py`); Tier B (real `firefly()` on synthetic curves) not done |
| 0.6 | A validation table | **Replaced** by the scoreboard (ADR 0023) |
| 1.1 | Settle the all-missions fit | **Cause found and fixed** (the folding of single-visit filters, ADRs 0020 and 0022); the HAT-P-26 b all-missions refit is campaign test B |
| 1.2 | Cross-instrument timing audit | (a) Iraclis against astropy **done**; (b) per-instrument offsets **done, inconclusive** (`validation/timing_audit_2026-12-07.txt`); (c) STScI time-stamp statement and (d) the offset-parameter decision **open** |
| 1.3 | HST: explain the geometry | **Open**: WASP-43 b a/R\* is 3.1 sigma from the paper's 4.951 and unchanged by the ExoClock change (0025) |
| 1.4 | Folded or not | **Decided by ADR 0010** (`all` when no filter has three curves); cost on TESS-heavy cases not checked |
| 1.5 | Prior influence | **Partly**: ADR 0026 (inclination), 0027 (a) |
| 1.6 | Regenerate the WASP-43 b report and the examples' numbers | **Open**: `docs/wasp43b-report.md` is from 2026-12-06 |
| 2.1 | Ephemeris models: quadratic, TTV statistics, orbital decay | **Partly done (ADR 0053, 0.41.0): a quadratic against a linear ephemeris, on any times and in every run.** Open: precession and sinusoids, `oc_fold`'s reference. First find the SPEARNET WASP-43 b tables (never fetched). Known weaknesses of the TTV summary (found 2026-12-06, not re-checked since): `oc_fold` never uses `t0err`; O-C is measured against the archive t0 with a fixed P, not a fitted linear ephemeris, so an ephemeris error looks like a trend; `mean_avg_err` has no clear meaning; the short-term periodogram had an empty frequency grid for curves spread over years. Plan: a linear ephemeris fitted to the per-epoch times with chi-squared, BIC and the slope's error (A-thano et al., arXiv:2303.03610 and 2604.05907, whose method sections must be re-read first), then orbital decay with TransitFit 4.3.0's `fit_ttv_taylor` (no methods paper describes it: cite the code and commit and say so), tested on injected signals (`inject_ttv_signal.py` in TransitFit). A worked comparison of constant period, decay and sinusoid by BIC is Yang et al., arXiv:2409.07865 (method read, not TransitFit) |
| 2.2 | Ground data properly: UTC to BJD_TDB, per-telescope detrending | **Open** |
| 2.3 | Spectroscopic light curves and a transmission spectrum | **Open**; needs 1.3 and 0.4 |
| 2.4 | Red noise in the fit | **Open** |
| 2.5 | `error_scaling` for the TESS path | **Open**; in the TESS improvements above |
| 2.6 | Other HST modes and JWST products | **Open**; WFC3 G141 is done (0032) |
| 3 | Engineering: what happens when the TransitFit pin moves, Python 3.12, the Iraclis licence, which tests need the network | **Open**; Iraclis is now a dependency (ADR 0032) |

From `docs/jwst-fitting-research.md` ("Suggested next steps", removed from it on 2026-12-15), still open and not
checked: fit TESS and JWST separately and compare the mid-times with the linear ephemeris, as the SPEARNET WASP-43 b
paper does; JWST systematics (trim the first integrations, a tilt or step term, order chosen by BIC, or build the
curve from `_x1dints`); each mode's throughput curve in place of the boxcars; JWST targets other than WASP-39 b
(WASP-96 b, NIRCam, NIRSpec, MIRI); and a warning when `nlive` is below about 10 per free parameter. **The step term has a case now (2026-12-23):** WASP-39 b's G395H
visit of programme 1366 has the mirror tilt that Alderson et al. (arXiv:2211.10488) correct, and Firefly's model runs through the middle of it (ADR 0061). **The warning is built (ADR 0077, 2026-12-24)**, and a quarter of 192 public transit curves have a jump of some kind. Next: a step term in the fit for the filters that have one, at the time found.

Lower priority, from the removed `docs/future-work.md`: test what `weighted_uncertainties` does to a batched TESS fit
before choosing a default; UltraNest as an optional cross-check sampler (not a dependency today); Python 3.12 and later
(`batman` imports `distutils`, so `setuptools` is needed; untested); the `kep` archive is downloaded and nothing reads
it; the light-curve cutoff does not require baseline on both sides (a known gap, ADR 0033); the WASP-43 b report and
README numbers were from TransitFit 3.4.1 apart from the TTV run (as of 2026-12-06).

Question for the owner, from the same file: the package metadata and `LICENSE` say GPL-3.0, which PR #18 changed from
MIT in the metadata; if MIT was meant, both must change. Whether to ask the TransitFit authors for a reference for the
changes since 3.4.1 is also open.

Dropped, on purpose: a quality gate on white-light products (no published criterion, ADR 0005); fixing the
sampler's seed (TransitFit has no `rstate`, confirmed 2026-12-15 by a search of every module; the scatter is
measured instead); an automatic rerun when `check_fold` fires (hours, and it hides the failure).

## Risks
- **Data access**: the SPEARNET data for WASP-43 b and WASP-11 b is "in the online journal"; its file names are not
  known. HAT-P-26 b's is (ADR 0009).
- **Compute**: a real fit takes from 20 minutes to over 11 hours (WASP-18 b), and fits run one at a time. The
  campaign's test A alone is about 37 hours. The quick test run (`-m "not slow"`) takes about 2 minutes; the full
  suite about 8.
- **One run is not a measurement.** Until test C is done, a difference below the sampler's scatter cannot be told
  from a real change.

## How decisions are made
The ADR template (`docs/adr/template.md`) asks for, **before the work**: an acceptance test with numbers, the
sources read (with page or equation) and not read, what would make it wrong and the test for that, and whether each
verification is independent data or regression. A result that does not meet its test is reported as it is, not
re-tuned.
