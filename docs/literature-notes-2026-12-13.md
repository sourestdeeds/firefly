# Literature notes, 2026-12-13

What was read for the open decisions of ADRs 0023 to 0029, and what it changed. Each PDF was downloaded from arXiv, its text extracted with pypdf and the passages named
below read from that text (not through a summarising tool). "Read" means those passages; nothing else in the paper is claimed. Papers cited by id were checked against arXiv.

## 1. The TransitFit paper (Hayes et al., arXiv:2103.12139, MNRAS 527, 4936): read throughout, Sections 1 to 4

| What the paper says (line numbers are those of the extracted text) | What it means for Firefly |
|---|---|
| **"For all five systems, we assume circular orbits"** and fit P, t0, a/R\*, i, per-filter Rp/R\* and limb darkening (l. 586-589): the five include the ground-based WASP-127 b and the TESS WASP-91 b and WASP-126 b | Supports ADR 0020's circular default. The paper did not test it. |
| **"We use an uncertainty multiplier of 10 for the LDC values, based on comparison of results from different grids in ExoCTK and ExoTiC-LD", for all five systems** (l. 589-592) | **Firefly's documents say the paper inflates it for JWST and HST only** (`config.py`, ADR 0009 and 0011, `jwst-fitting-research.md`, the roadmap). That is wrong: the paper used 10 for the ground and TESS fits too. Firefly uses 1 for TESS, ground and Kepler. Not yet tested whether 10 changes a TESS fit. |
| "The likelihood function for the fitting includes an additional error-rescaling term (f_e)", and the TESS figures show errors "scaled using the retrieved f_e" (l. 185-188, 1007, 1158: f_e = 1.17e-4 for WASP-126 b) | The paper's own TESS fits rescale the errors; Firefly's TESS-only path does not (roadmap 2.5): published support for item 2.5. |
| Detrending: a second-order polynomial for the ground, TESS and JWST curves, **depth-conserving** (d(t0) = 0, Eqs 15-23); a custom model for HST (Eq. 29) (l. 409-482, 827, 1247) | Firefly's default is the n-th order depth-conserving polynomial of TransitFit. |
| TESS: 120 s PDC_SAPFLUX, data more than 2.5 t14 from the predicted mid-transit discarded, 26 and 180 transits (l. 764-776, 897) | The cut Firefly makes is its own `cutoff` and `window`; not compared. |
| The coupled LDTk fit changes Rp/R\* by up to 8% against independent LD, and a/R\*, i too (WASP-127 b: a/R\* 7.837 against 7.333, i 89.64 against 86.36; Table 3); coupled LD has "up to an order of magnitude" smaller LD errors for TESS (l. 702-712, 873-878) | The limb-darkening mode moves the geometry, so it must be part of any comparison. |
| **Table 6: WASP-43 b from one HST waveband (1.135-1.158 um), TransitFit: a/R\* 4.951 +0.026 -0.034, i 82.44, against Kreidberg et al. 4.872, 82.1** (l. 1209-1216); the authors call the discrepancy in a "something to investigate" | **The scoreboard's target for WASP-43 b a/R\* (4.951 +- 0.034, "paper") is this single-band fit**, which differs from Kreidberg's value and from the other published values (NASA consensus 4.864). The baseline's 3.1 sigma "failure" of WASP-43 b a/R\* (4.826 +- 0.022) is partly the choice of target: against 4.864 it is 1.7 sigma. See ADR 0023. |
| Batched mode: max parameters per batch, filters spread over batches for coupling; folded mode: fit each filter, fold with the weighted P and t0, then fit (l. 527-561); TTV mode needs P fixed and uses Gaussian t0 priors 0.007 d wide (l. 982-984) | Firefly's 0.007 d t0 width matches the paper's. |

Not read: the Appendix posterior plots; Sections 3.1 and 3.5 were read for method, not for their spectra.

## 2. What the SPEARNET group's own TransitFit fits use (A-thano et al.): the prior tables read

| Planet (paper) | P | t0 | i | a/R\* | Rp/R\* | e | host values | live points |
|---|---|---|---|---|---|---|---|---|
| HAT-P-26 b (2303.03610, Table 5) | 4.234516 fixed | +-0.01 d, Gaussian | **88.0 +- 0.5, Gaussian** | **13 +- 1, Gaussian** | uniform 0.06 to 0.08 | 0 fixed | Teff, [Fe/H], log g fixed | 1000, slice sampling 10 |
| WASP-43 b (2604.05907, Table 4) | 0.813474 +- 1e-6 | +-0.002 d | **uniform 80 to 84** | **uniform 4 to 6** | uniform 0.14 to 0.17 | 0 fixed | fixed | not stated for TransitFit |
| WASP-11 b (2604.05570, Table 3) | 3.722479 +- 1e-6 | +-0.002 d | **uniform 86 to 90** | **uniform 11 to 14** | uniform 0.11 to 0.15 | 0 fixed | fixed | not stated for TransitFit (1000 for the atmospheric retrieval) |

All three centre their windows on the discovery paper's values (Hartman 2011, Hellier 2011, Bakos 2009), chosen by hand; no rule is stated. **This is the only published practice for prior widths that was found.** Against Firefly's 20% of the value
(17 degrees on the inclination, 20% on a): the inclination windows are 4 degrees wide (or sigma 0.5), several times narrower than ADR 0026's proposed 3 degrees, and the a/R\* windows are 8%, 13% and 20% of the value.
Firefly's proposed floor sits inside the range these authors chose; the current 17 degrees is far outside it. All three assume a circular orbit, as Firefly does for non-detected e. The WASP-43 b paper fits the TESS curves as their own group (ground, HST, TESS, JWST fitted separately) and
combines the results with a weighted mean (a/R\* 4.845 +- 0.003, i 82.12 +- 0.01), whose very small errors come from combining groups. Limb darkening: coupled LDTk in HAT-P-26 b and WASP-11 b; ExoCTK values for WASP-43 b, fixed for HST.

## 3. Who else has used TransitFit

OpenAlex lists 11 works citing the TransitFit paper and Semantic Scholar 6 (ADS and Google Scholar cannot be reached from here, so this is a lower bound). Citing is not using. Authors in brackets.
- **SPEARNET authors (Kerins, Awiphan, A-thano, Jiang, Yang):** the WASP-43 b and WASP-11 b papers (2026), HAT-P-36 b (Janiak et al., MNRAS 2026), HAT-P-43 b (Sareh et al. 2025, TransitFit named 10 times), HAT-P-26 b (2023), HAT-P-37 b (2022), K2-237 b (Yang et al. 2024: cites it, uses its own MCMC).
- **Outside the group:** Talafha et al. 2025, WASP-52 b, *New Astronomy* (Egypt; "multifilter photometric" fits): cites the paper, **paywalled, so whether it used TransitFit is not verified**. Ivashtenko & Zackay (arXiv 2501.03019) cite it once as an example of fitting a trend with a polynomial: not a user. Chen & Ji (a JWST-era review) cites it: not a user. Lynch (Open University project, 2025): compares HOPS, EXOTIC and AstroImageJ; cites it in the review: not a user.
- **So no independent use of TransitFit for a published fit was confirmed.** This matters: the pinned fork and Firefly are, for now, tested against the group's own use only.

## 4. ExoClock IV (Kokori et al., arXiv:2511.14407): Sections 2 and 3.1 read (l. 420-870)
- Light curves of Kepler, K2 and **TESS up to the end of 2023** and literature mid-times: each light curve is fitted with PyLightcurve (limb darkening from ExoTETHyS and Phoenix, 3 sigma clipping, **the provided uncertainties scaled by the RMS of the normalised residuals**, then MCMC on Rp/Rs, mid-time and the detrending), a second-order polynomial in time for the space data.
- The ephemeris is a line fitted to the epoch and mid-time pairs with MCMC, and **the uncertainties are scaled up by the RMS of the normalised residuals** "to consider excess noise" (l. 801-810). The quality cuts include O-C within 3 sigma of observations at a similar time.
- Consequences for ADR 0025: (a) ExoClock's errors are already inflated by the residual RMS, and the forward test still needed x2.05; (b) its ephemerides contain the TESS data up to 2023, so **a Firefly fit of a planet observed by TESS before 2024 uses a prior that already contains those curves**: the ADR scored only sectors from 2024, so the test is independent, but a real fit is not (the prior width, error x2.05, softens it; it is not removed). N. A-thano (SPEARNET) is a co-author of ExoClock IV.

## 5. CHEOPS: Benz et al. (arXiv:2009.11633) the KELT-11 b analysis, and Maxted et al. (2111.08828) Sections 2.4, 2.5, 2.7 and 2.9
- Benz et al. fit the same reference transit as the fixture with pycheops: **101 exposures in a narrow roll-angle range removed for scattered moonlight (about 200 ppm excess scatter), 8 discrepant exposures removed**, a linear instrumental model with the aperture contamination and **sin and cos of the roll angle for n = 1, 2, 3**, a Gaussian process for stellar granulation (about 200 ppm, correlated over 30 minutes to 4 hours), a white noise term, a fixed period, uniform priors on cos i, log k and log(a/R\*), power-2 limb darkening from the literature; k = 0.0463 +- 0.0003, residual RMS 198 ppm.
- Maxted et al.: the terms to include are a model selection problem solved with Bayes factors (Savage-Dickey, one parameter at a time), roll-angle terms "can be ignored if the trends with roll angle are weak"; moonlight "glint" (a bright object within 24 degrees) is modelled with a periodic cubic spline in the roll angle or the Moon's position angle (`add_glint`) and that spline "accounts for much of the instrumental noise due to spacecraft roll angle".
- Consequence for ADR 0028: Firefly's CHEOPS reader has no glint treatment, no Gaussian process and no contamination term; it keeps the exposures Benz removed. The correlated stellar noise of this star (about 200 ppm) is larger than the white noise per point (about 160 ppm), so the fit errors will be too small.

## 6. Finite exposure time (Kipping, arXiv:1004.3741), Sections 2 and 3 read
- Integration time stretches ingress and egress, so **b is overestimated and a/R\* and the stellar density are biased**; "the integration time should be included when we generate our model light-curves rather than attempting ad-hoc corrections" (l. 326-333).
- The number of sub-samples is **not a fixed sub-step**: it is chosen so that the model's maximum systematic error is below the observational uncertainty; for a trapezoid the error at a contact point is delta x I / (tau x 6 (N-1)^2), delta the depth, tau the ingress duration, I the integration time (Eq. 33), and for Kepler-5 b N = 5 (m = 2) is enough for 130 ppm errors.
- **This overturned ADR 0028's rule** (sub-steps of at most 2 minutes, from a sentence in Yang et al.). Measured against a 200-point reference (the worst of 25 phasings): Kepler-7 b 361 ppm at N = 1, **39 ppm at N = 14**, 7 ppm at N = 60, against errors of 87 ppm per point; **TrES-2 b 109 ppm at N = 14, more than its 80 ppm error**; K2-237 b 127 ppm at N = 14 against 300 ppm. The error falls as 1/N^2, so the factor needed depends on the transit (depth, ingress) and the noise, as Kipping says. ADR 0028 now chooses it from that criterion.
