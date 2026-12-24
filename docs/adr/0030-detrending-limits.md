# 0030: The limits on the detrending coefficients

- Status: **Proposed, a future plan** (2026-12-13; the owner asked for it to be written down now and run later, after ADR 0029's steps and the current screening runs). Nothing is built. **Arm B was run only together with ADR 0040's bound (called B5) and only on four planets of six by 2026-12-20; it was not better than ADR 0040's D5 and is not adopted; see "Results, arm B with the bound (B5)"** **Settled for TESS alone by ADR 0055 on 2026-12-24 (0.66.0):** the curves are divided by their median and the limits are 1000 e-/s as a share of the star's flux.
- Date: 2026-12-13

## Feature
TransitFit bounds every detrending coefficient with a uniform prior, `detrending_limits`. Firefly sets it by pipeline: **+-1000 for TESS only, +-1 for any run that includes another mission**
(`FitConfig.resolve`). The two numbers go with two conventions. The TESS-only path cuts its curves in raw e-/s (`normalised=False`) and the multi-mission path divides each curve by its median
(`normalised=True`, flux near 1). A fixed limit in e-/s means a very different thing for different stars, and folding the TESS pipeline into the multi-mission one (ADR 0029) forces a choice.
This ADR is the plan to decide the convention and the number on evidence, and to do it as its own change, not inside the integration steps.

## What was measured (2026-12-13, the baseline of ADR 0023: 13 TESS-only runs, frozen 0.22.1 snapshot, one run each)
The fitted detrending coefficients (`dN_M` rows of `Complete_results.csv`) against the +-1000 limit, with the flux level of each star from the normalisation constant (1/norm):

| Run | Flux level (e-/s) | Coefficients | Beyond 900 | Largest | Median error |
|---|---|---|---|---|---|
| 55 Cnc e | 1.3e6 | 244 | 6 | 989 | 404 |
| KELT-11 b | 2.1e5 | 42 | 4 | 955 | 560 |
| WASP-127 b | 2.3e4 | 60 | 3 | 993 | 1.4 |
| WASP-18 b | 4.8e4 | 448 | 1 | 999 | 10 |
| the other 9 runs | 1.7e3 to 2.1e5 | 6 to 276 | 0 | 5 to 297 | 0.3 to 34 |

Two different things happen. For the brightest stars (55 Cnc e, KELT-11 b) 1000 e-/s per day is 0.08% and 0.5% of the flux, the coefficients have errors of 400 to 560 and some touch the limit: the
bound is tight. For WASP-127 b a coefficient sits at 993 with an error of 1.4 on a star of 2.3e4 e-/s, where 1000 is 4% per day: the bound is loose and a polynomial has run away to it. A relative
limit would treat the stars alike. **Not checked:** which of the coefficients are the linear and which the quadratic terms (their units differ), whether the pegged values coincide with the fits that
failed the scoreboard (KELT-11 b inclination, 55 Cnc e), and the multi-mission +-1 on normalised flux against the same test (it has not been run on TESS curves).

## Scientific basis
- The TransitFit paper (Hayes et al., arXiv:2103.12139, Eqs 15 to 23, read): the detrending is an n-th order polynomial that conserves the depth, d(t0) = 0, so a coefficient is a slope in the units of the flux per day
  (per day^n); a 0-th order term is not fitted because it is degenerate with the normalisation constant. **The paper states no limit and no rule for one**; its demonstrations use a second-order polynomial for
  TESS, ground and JWST curves.
- ExoClock IV (arXiv:2511.14407, Sec. 2): a second-order polynomial in time for Kepler, K2 and TESS light curves; no limits stated.
- **There is no published support for a particular number.** The choice is a numerical one (stay clear of the limit, do not let the polynomial run away) and has to be shown by the scoreboard.

## Acceptance test (written before any fit)
The question is whether bounds relative to each curve's own flux do better than the present ones. Arms, each a run of the same planet with the same snapshot, nlive 800:
- **A, the baseline:** raw e-/s, +-1000 (the existing runs, not repeated).
- **B, relative +-1:** curves divided by their median as the multi-mission path does, +-1 (flux per day, so 100% per day).
- **C, relative, tighter:** the same, +-0.1 (10% per day); added only if B leaves a coefficient beyond 90% of its limit.
Planets (one run each, cheap first): 55 Cnc e (0.5 h in the baseline), KELT-11 b (0.1 h), WASP-127 b (1.1 h) as the cases where the baseline's coefficients reach the limit, and WASP-39 b (0.8 h) as a clean control. WASP-18 b (11 h) only if the others are
clean. Then the held-out planets of ADR 0023 in the final pass.
**Right:** (1) no coefficient of any fit beyond 90% of its limit in the chosen arm; (2) on every planet no parameter (a/R\*, i, Rp/R\*, P) moves away from its target by more than 1 combined sigma and more than the
scatter that is known by then (the one-run baseline has none: the four-run scatter of WASP-39 b and WASP-43 b, `validation/overnight/variance_2026-12-11.md`, is the stand-in until the repeat runs of ADR 0031 exist);
(3) the reason to change shown: the coefficients stop touching the limit, or an error shrinks, or a result moves towards the target, on at least one of the four planets without any getting worse.
**Wrong:** a planet moves away from its target by more than the criterion in the chosen arm; or the arms give the same fits (then the limits are irrelevant for the fit and the choice is only about tidiness, to be said plainly).
A sampling time more than twice the baseline's is reported, since 55 Cnc e's fit took four times as long with a tighter inclination prior (ADR 0026) and the detrending limits could do the same.

## Decisions
**Added 2026-12-22:** arm B alone was run in ADR 0047 (its B0: KELT-11 b and WASP-127 b, no transit in either), and limits of 1000 e-/s as a share of the star's flux, with the bound, did rescue both where +-1 did not. ADR 0055 puts that convention to the scoreboard; its answer decides this ADR.

None yet. Proposed order: after ADR 0029's steps 1 to 4 are merged and the screening of ADR 0026 is read, so that the one change changes only the curve files and the limits (the dry run of
`validation/scoreboard/dry_run.py` will show every planet's cut curves as changed for arms B and C, which is the expected difference, not a failure of the step).
Whether the normalisation is Firefly's own (`CurveSet.split(..., normalised=True)`) or TransitFit's `normalise` option is part of the test: the TESS-only path leaves it to TransitFit now.

## Expected behaviour
A TESS-only user sees no new argument; the default limits follow the flux of each curve. `detrending_limits` still overrides. The priors table gains no row; the run prints which convention it used.

## Verification
By the arms above and the scoreboard (`compare.py`), with the dry run showing the curve files as the only input that changes. **Independent data:** the published values of the scoreboard planets (except WASP-43 b's
a/R\*, whose "paper" target is a TransitFit fit; see `docs/literature-notes-2026-12-13.md`). **A regression check:** the baseline's own coefficients.

## What would make this wrong
- Fits whose coefficients were pegged are not worse for it: the limit is harmless and the change gains nothing.
- A relative limit hides a real trend on a few planets with strong systematics (scattered light); the held-out pass looks for it.
- The TESS PDCSAP flux is already corrected for systematics, so no limit is needed (+-1000 and +-1 give the same fit): the arms would show it.

## Results, arm B with the bound (B5; 2026-12-20, four of the six planets read)
**What was run.** Arm B alone (median-normalised curves, +-1, no bound on the normalisation constant) **was not run**. The queue ran **B5**: arm B plus ADR 0040's bound on each curve's level, +-5% (`NORMALISED=1 NORM_TOL=0.05` in `~/DEV/firefly-runs/norm_1219b/`), one run each, the 0.34.2 snapshot, nlive 800, 8 processes: 55 Cnc e, KELT-11 b, WASP-127 b and HD 3167 b read first, and WASP-39 b and WASP-43 b (the clean controls) read later the same day. The numbers and the comparison with D5 are in ADR 0040, "Results, the per-curve arm B5". So the arm's own effect cannot be told from the bound's, except by the comparison with D5 (the bound alone, raw flux, +-1000), which is where the differences are.

**Against the criteria above (as far as they can be read):**
1. **No coefficient beyond 90% of its limit: not met.** KELT-11 b has 5 of 42 beyond 0.9 of +-1 (the largest 0.984, median error 0.56); 55 Cnc e, WASP-127 b and HD 3167 b have none (largest 0.038, 0.71 and 0.063). With +-1000 e-/s, ADR 0030's own table had 4 of 42 beyond 900 for KELT-11 b: the limit is touched in both conventions for that star. By the ADR's own rule arm C (+-0.1) is now called for; **it was not run**.
2. **No parameter moves away from its target by more than 1 combined sigma and the known scatter: not met.** HD 3167 b moved from the good unbounded run (a/R\* 4.62) to 3.74 against a published 4.48; the other three planets fit no transit in the baseline either, or (55 Cnc e) fit one with a/R\* no nearer than before, so the criterion tells little there.
3. **The reason to change shown, on at least one planet and none worse: not shown.** 55 Cnc e now fits a transit, which ADR 0040's D5 did too and which comes from the bound; KELT-11 b and WASP-127 b fit no transit under B5 where D5 did, so against D5 two planets are worse.
- **The controls (WASP-39 b and WASP-43 b): criterion 2 met, criterion 1 met.** B5 reproduces the existing fits to under 0.1 combined sigma (WASP-39 b, against D5 and two older baselines) and 0.5 (WASP-43 b, against its 0.32.0 baseline); the largest coefficient is 0.027 and 0.175 of the limit 1, so nothing is near +-1. **On the planets that were already right, the relative convention changes nothing that can be seen**, which is the result ADR 0030's "the arms give the same fits" branch describes for them; the arm does not make them better either, so there is no reason to change shown from them (criterion 3).
- **Sampling time:** 1.3 to 2.4 times D5's where a transit was fitted (55 Cnc e 2 h 24 min against 59 min and 22 min for the baseline); not clean, see ADR 0040.
- **Wrong if:** "a planet moves away from its target by more than the criterion in the chosen arm": HD 3167 b does against its good baseline, and KELT-11 b and WASP-127 b remain unfitted. **The arms do not give the same fits**, so the limits are not irrelevant to the fit.
- **Added 2026-12-20 (55 Cnc e, ADR 0040's section on the repeat and the jitter term).** A second, independent B5 run of 55 Cnc e (seed None) moved a/R\* by 1.0 and the inclination by 1.1 combined sigma, so one B5 run's geometry is good to about 0.2 in a/R\*; B5 with a per-curve jitter term gave the same geometry (0.4 sigma) with errors 1.5 times wider. **Nothing in those three runs bears on whether the +-1 limits or the median normalisation cost KELT-11 b and WASP-127 b their transit** (55 Cnc e fits one under B5 and under D5 alike), and arm B alone is still not run.
- **Added 2026-12-20 (WASP-18 b, ADR 0040's section on it).** B5 on WASP-18 b (224 curves) gave Rp/R\* 0.09735, a/R\* 3.498 and i 84.24, within 1.6 combined sigma of the 0.32.0 baseline (0.09752, 3.487, 84.10; one run each); the largest detrending coefficient was 0.56 of +-1, with none beyond 90%, where the baseline run read here had 44 of 448 beyond 90% of +-1000 (this disagrees with the table at the top of this ADR for WASP-18 b, which was read from another run and is not reconciled). On a planet that was already right the relative convention changed nothing beyond the run-to-run scatter, as for WASP-39 b and WASP-43 b.
- **Added 2026-12-20 (HD 3167 b, ADR 0040's section on it).** A second B5 run of HD 3167 b gave a/R\* 4.81 +- 0.47, i 89.2 and b 0.07 (in the good mode), where the first gave 3.74, i 80.3 and b 0.63: the two differ by 1.6 combined sigma in each of the three, so B5 on this planet is the unbounded baseline's one-in-two again, not a settled result. A tighter a/R\* prior (`a_prior_width=0.05`, raw flux, +-1000) gave the good mode in both of two runs with errors halved; the prior excludes the bad mode (7.7 prior widths away) rather than the data choosing against it. Nothing here bears on the +-1 limits themselves.
- **Open:** whether the +-1 relative limits are what made B5 worse than D5 (a hypothesis in ADR 0040, not tested); the clean control (WASP-39 b, WASP-43 b) is unread; later jobs (55 Cnc e with `a_prior_width` 0.05, `window_phase` 0.10 and a jitter term and a repeat, HD 3167 b twice with `a_prior_width` 0.05 and a B5 repeat, WASP-18 b B5) are queued.
