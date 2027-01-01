---
name: firefly-decisions
description: Use before changing a default, a prior or how a fit is set up in Firefly, or when asked why it does what it does - limb darkening, level bound, detrending, period and ephemeris priors, window cap, eccentricity, a/R* width, nlive, folding, curve sampling.
---

# Decisions that matter, and why

Moved here from CLAUDE.md so that it loads only when a default is looked at. A decision made or changed by an ADR is written here too.

## Decisions that matter, and why

- **Each instrument mode is one TransitFit filter** (boxcar bandpass in nm for JWST,
  the transmission file for TESS). In folded mode P, t0, a, inc are shared and Rp/R*
  and limb darkening are per filter. This matches the TransitFit paper.
- **Joint TESS+JWST in one TransitFit run is Firefly's own extension.** The SPEARNET
  WASP-43 b paper fitted each mission separately and combined the results. A joint fit
  with shared orbital parameters does have a published precedent with another code:
  Carter et al. (arXiv:2407.13893, Methods, "White Light Curve Analysis") fitted seven
  JWST white-light curves, six NGTS curves, one TESS light curve and radial velocities in
  one dynesty run (found 2026-12-15). State both wherever the joint mode is described.
- **Level bound and detrending limits.** Curves are divided by their median and the fitted level is held within 5% of 1 (`level_bound`) **by default for every fit which includes TESS, since 0.73.0** (ADR 0055, 0062), where the
  baseline is a polynomial with no limits of the user's own and no timing fit. TESS alone then has limits of 1000 e-/s as a share of the star's flux. `level_bound=False` gives raw flux and `[[-1000, 1000]]` for TESS alone.
  Without the bound `detrending_limits` resolves to `[[-1, 1]]` for several missions or any but TESS; wide limits let the polynomial run away on flux normalised to 1.
- **Period prior.** Both pipelines move the t0 prior to the transit epoch nearest the
  data and narrow P to the archive uncertainty (fixed if there is none)
  (`Retrieval.centre_ephemeris`, ADR 0004). The TESS-style prior (sigma = P x 1e-3,
  t0 at the archive epoch) let WASP-43 b land at the wrong phase on 4.3.0 (P 0.81426
  against 0.81347), and put the JWST transit at the wrong phase in joint fits.
  Skipped for `fit_ttv` (P is already fixed and the O-C uses the archive t0) and for
  `edit_priors=True` (was `auto=False`; the user's edited priors are kept, in every choice of missions since 0.40.0, ADR 0052).
- **Normalisation.** Split curves are median-normalised in Firefly, not with
  TransitFit's `median_normalisation`, which crashed on `None.flux` in 3.4.1 when there
  was more than one filter. 4.3.0 skips the empty slots; Firefly's own step is kept.
- **The normalisation constant's prior is the cause of the no-transit fits (ADR 0040, read from TransitFit's code and tested on 55 Cnc e, KELT-11 b and WASP-127 b).** TransitFit gives each curve a constant with a uniform
  prior from 0.5/max to 1.5/min of its flux, and a flat model (a planet which misses the star) scores a constant 1e7 in chi-squared; for precise photometry a transit model with a wrong constant scores worse than that, so the sampler
  sits on the plateau. `level_bound` removes it. With limits of +-1 the bound failed on two planets, and the limits were the cause (ADR 0047). `normalise_limits` is **one pair for the whole retrieval**, so a bound needs curves
  divided by their own median first. For missions other than TESS it is an option, with limits which follow the length of the curves (`Mission.trend_limit`). An entry of `external_curves` takes `exposure` in minutes.
- **Window cap (ADR 0037, 0.32.0).** `window_phase=0.15` limits each transit window to 0.15 of the period either side (never
  under 1.5 transit durations), because a whole-orbit window holds the secondary eclipse and phase curve, which a per-epoch
  quadratic cannot follow (WASP-18 b's Rp/R\* 0.0992 became 0.0975, published 0.0972). **Kept as the default by the owner
  (2026-12-19) with the caveat that the benefit is shown for one planet**: four planets fitted out of sample showed no harm and
  no benefit. Documentation must not say it improves fits in general.
- **`error_scaling` and `ldtk_uncertainty_multiplier`.** For JWST-containing fits they
  default to `True` and `10`. `error_scaling` is a per-curve jitter added in quadrature
  as a fraction of the flux, with a log-uniform prior in TransitFit 4.3.0, and the limits are set to
  `[1e-7, 1e-2]` (TransitFit's default 1e-7 to 10 is far too wide). For TESS alone `error_scaling` is an option, off by default (ADR 0084), and the multiplier is
  10 since 0.80.0 (ADR 0090: the 14 planets came closer; on injections (0087) the errors stayed too small).
- **`nlive`.** The dynesty FAQ suggests about 10 live points per dimension for slice
  sampling. `nlive=50` with 19 to 34 parameters gave wrong-phase TESS and joint fits,
  two identical runs even disagreeing. 400 to 800 converged. JWST-only has few
  parameters and is insensitive. **The default is 800, what the acceptance runs use, and `nprocs=None` takes the cores less 2, at most 8 (ADR 0068)**; it was 2000 and 1, which no run had tested.
- **Folded fits combine P and t0 together (ADR 0022).** TransitFit averaged the filters' P and, separately,
  their t0, which can put a precisely timed single visit minutes off the folded curve; the fork combines
  them with their correlation and reports the same values. Check each folded run's log for "combined
  jointly from N fits"; "averaged separately" means the old method ran, with the reason.
- **Ephemeris source (ADR 0025, the owner's choice 2026-12-11).** The period and t0 priors start from ExoClock's ephemeris where it
  has the planet (closer to TESS transits from 2024 on than NASA's for 85% of 318 planets; its errors are about 2x too small and
  are inflated by 2.05 for the period prior), NASA's otherwise. A guard lets NASA replace it when the two disagree beyond 3
  (inflated) sigma and the planet's own timings favour NASA by 3 standard errors. The data ephemeris (ADR 0015) still replaces the
  prior's centre whenever its period error is smaller than the archive's width, and the sampler fits P either way. **NASA's is used outright when ExoClock's inflated error today is over 10 minutes and NASA's under half of it (ADR 0058, 0.47.0): HD 3167 b's
  priors had been an hour off, in every fit up to then.** ExoClock states
  no licence; the output cites Kokori et al. `ephemeris_source='nasa'` is the earlier behaviour.
- **Eccentricity (ADR 0020, the owner's choice 2026-12-10).** A transit cannot measure `e`, so a fit with
  JWST or external curves fixes a circular orbit when the NASA `e` is under 2.45 times its error
  (`PriorBuilder.choose_orbit`; `fit_eccentricity` overrides). `priors()` by hand is unchanged. **A TESS-only fit fixes a circular
  orbit unless `fit_eccentricity=True` (ADR 0039, owner 2026-12-19, 0.34.0)**: transits alone cannot measure `e`, and the free `e` of 0.079 +- 0.020 for WASP-12 b
  (archive 0.0447) put its a/R* and i outside the published ranges; circular, both are inside. The evidence is offline MAP fits and real fits of WASP-12 b and WASP-4 b. **Except (ADR 0066): where NASA has an `e` of 2.45 errors or more that is no tide (w within 30 degrees of 270 and e under 0.1) and that moves a/R\* by 3% or more, the circular orbit with the same transit is fitted and the posterior converted** (`PriorBuilder.archive_orbit`, `utils/geometry.circular_twin`, `posterior.convert`; `orbit.json`). **Never hold a non-zero `e` in a folded TransitFit fit:** its last stage fixes t0, and for an eccentric orbit t0, b and a/R\* are tied.
- **The width of the a/R\* prior (ADR 0051, an option, off by default).** `a_prior_width='star'` takes centre and width from the host (Kepler's third law; floors of 5% in mass and 4.2% in radius), as the published fits of 55 Cnc e and HD 3167 b do. A
  tight prior makes a/R\* look right by itself: judge it by Rp/R\*, b and the pull of the posterior, never by a/R\*. The default stays 20%: its acceptance runs (2026-12-22) did not meet criteria 1 and 2.
- **Curve sampling.** `curve_sample` samples within each filter
  (at least one curve per filter) so a filter can never be dropped.
- **Density plots** are per filter (`read_fitted_lc` and `density_scatter` take
  `filter_idx`, `epochs`, `suffix`; defaults reproduce the TESS behaviour). Missions are
  never pooled because their scatter and cadence differ by about 10x.
