# 0030: The limits on the detrending coefficients

- Status: **Proposed, a future plan** (2026-12-13; the owner asked for it to be written down now and run later, after ADR 0029's steps and the current screening runs). Nothing is built, no fit has been run for it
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
