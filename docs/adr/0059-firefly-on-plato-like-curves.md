# 0059: Firefly on simulated PLATO light curves

- Status: Accepted as an experiment (criterion 2 met, 1 and 3 not met, so by 4 nothing is extended; no code of the package changes)
- Date: 2026-12-22

## Feature
PLATO is to be launched in 2027 and its first public light curves are expected in 2028, so there is nothing for a `mission='plato'` to download and no file format to read. What can be asked now is whether Firefly would get PLATO's planets right. PLATO's curves will be very precise and of bright stars, which is where TESS fits
have lost the transit (ADR 0040). They would be fitted today as curves of the user's own (`external_curves`), which are divided by their median, with detrending limits of +-1 and no bound on their level: the combination that lost KELT-11 b and WASP-127 b (ADR 0047, arm B0).

## Data
"Simulated PLATO light curves Oxford 2025" (Talens et al., doi:10.5287/ora-aeaxy98vd): 2,000 stars of PLATO's first field over 736 days, with photon noise, granulation, oscillations, spots and instrument systematics, public **without planets** at 600 s; the version with planets is embargoed. The catalogue of the simulated planets is public
(period, epoch, Rp/R\*, a/R\*, impact parameter, limb darkening), so the transits are put in here from it, averaged over the 600 s. The terms are Oxford's own and not an open licence: no part of the data goes into this repository.

## Scientific basis
Talens et al. 2026 ([2609.15493](https://arxiv.org/abs/2609.15493)) describe the simulations; Section 2.1 was read by an agent, with the README of the data read directly. The passband is taken as 500 to 1000 nm, from memory and not from a paper: it only sets the limb darkening prior, whose width is ten times LDTk's here.

## Acceptance test (written before the runs)
**Planets, by rule:** of the catalogue `inner`, those with 5 to 25 transits, an impact parameter under 0.8 and an expected S/N (depth over the scatter of the mean of all points in transit) over 20, sorted by that S/N; eight, evenly spaced from the first to the last. **Priors:** the truth moved by a Gaussian draw of 5% in a/R\* and Rp/R\* and 0.5 degrees
in the inclination, with P and t0 as a discovery would give them. `nlive` 400, 4 processes.
- **Arm A, as today:** `mission='external'`.
- **Arm B, bounded:** the same with the level held within 5% of 1 and detrending limits of +-0.01 of the flux per day (chosen: under the +-0.0007 to 0.14 that `level_bound` gave TESS stars, and over the variability of these).

1. The check before the fit (ADR 0054) finds all eight at S/N 7.1 or more, with a depth within 15% or 3 errors of the truth.
2. **Prediction:** arm A loses the transit (b above 1 + Rp/R\*, or curves at a wrong level) of at least one planet.
3. **Arm B is good enough** if it loses none, Rp/R\* is within 3 errors of the truth for at least seven of eight and its median distance from the truth is under 3%.
4. If 2 and 3 both hold, the bound is needed for curves other than TESS's, and an ADR to extend `level_bound` to them follows, with its own runs on real data. If A loses none, there is no reason to. If B fails 3, what failed is reported and nothing is extended.

## Results (2026-12-22, `validation/plato/results_2026-12-22.txt`; package 0.47.0)
1. **Not met.** The check finds seven of the eight at S/N 7.1 or more; B5 has 5.0. The depth is within 15% or 3 errors of the true mid-transit depth for seven; B1 reads 0.82 +- 0.012 of it (b 0.53, and the check's shape has the archive's b of 0).
2. **Met.** Arm A loses all eight: b from 3.5 to 47 and 6 to 19 curves at a wrong level in each.
3. **Not met.** Arm B loses none and Rp/R\* is within 3 errors for seven of eight, but the median distance from the truth is 3.4%, not under 3%.
4. **3 does not hold, so nothing is extended.** What failed is below. Arm A does show that the unbounded level loses the transit in curves other than TESS's.

| Planet | True b | Rp/R\* from the truth (reported error) | b | Verdict |
|---|---|---|---|---|
| B0 | 0.05 | +7.7% (6.7 errors) | 0.66 | no problem found |
| B1 | 0.53 | -2.8% (0.8) | 0.32 | caution |
| B2 | 0.02 | +6.7% (2.8) | 0.69 | no problem found |
| B3 | 0.30 | -1.4% (0.5) | 0.07 | no problem found |
| B4 | 0.28 | -2.5% (1.0) | 0.08 | no problem found |
| B5 | 0.01 | +8.0% (2.7) | 0.50 | no problem found |
| B6 | 0.43 | -1.1% (0.2) | 0.17 | caution |
| B7 | 0.45 | +4.0% (1.1) | 0.63 | no problem found |

## Why the radii are off
Not planned before the runs, so there is no acceptance test: this is a diagnosis. `validation/plato/bias.py` fits the runs' curves by least squares with TransitFit's model (a quadratic per curve, LDTk's prior, the priors of the run) and changes one thing at a time; adds up a posterior over b; and puts
the same transit at 38 to 50 other times of the same star and in white noise. Its smearing agrees with batman's own to 0.6 ppm. For B0 it gives the run's answer (+7.8 +- 1.2% and b 0.66, against +7.7 +- 1.1% and 0.66).

Where the distance of the reported Rp/R\* comes from, in points of per cent:

| | B0 | B2 | B5 |
|---|---|---|---|
| Reported | +7.7 | +6.7 | +8.0 |
| **The 600 s points modelled as instants** | **+6.2** | +0.7 | -0.1 |
| **The most likely sample is reported, not the median** | -0.1 | **+4.5** | +1.5 |
| b cannot be under 0, and its prior is flat | +0.9 | +1.5 | +2.0 |
| **This star's noise at these transits** | +0.6 | -0.4 | **+4.4** |
| The baseline held in the folded fit | 0.0 | +0.3 | +0.2 |

- **B0 is a wrong model.** Its ingress lasts 7.7 minutes and a point 10. The truth without any noise comes back as +6.9% and b 0.63; smeared, as +0.2% and 0.09. It does not average out: at 38 other times of the star the median is +6.3%, and 89% are beyond 2.5 errors (none when smeared). The folded curve rejects the true shape as an
  instant (31.7 in -2 ln L above the best) and accepts it smeared (0.3). Smeared, the posterior is +1.5 +- 1.8%. For the others smearing moves the posterior median by under a point.
- **B2 is mostly the choice of the reported value.** TransitFit reports the most likely sample. The likelihood hardly depends on b here (the truth is 3.1 above the best in -2 ln L, the reported point 1.8), so that sample can lie anywhere along the line on which Rp/R\* and b rise together.
  The posterior median of the same curves is +2.2 +- 3.8%.
- **B5 is mostly noise, and the noise is correlated.** The scatter of the depth at other times of this star is 1.6 times that in white noise (B2 1.3, the others 0.9 to 1.2, each known to about 15%), and at the real transits the noise adds 7% to the depth, one such scatter. It averages out: the median at the other times is
  +1.6%, as in white noise (+2.1%), with a scatter 1.6 times larger. The scatter of the posterior median is then 1.1 of its error, so the error of an unconstrained fit is not too small; with a/R\* held to 5% by the star it would be 1.8 times too small.
- **The boundary at b = 0** gives +0.9 to +2.0 points for the three, up to 0.7 of an error. The same transits at b = 0.5 read 0.3 to 1.3 points low instead, since a flat prior pulls b towards the middle from both sides.
- **Not causes.** Limb darkening: the true law, LDTk's and LDTk's with ten times the width differ by at most 0.5 points without noise, although LDTk's prior disfavours the true law (by 43 in chi-squared for B2). The order of the baseline: no effect without noise. With this star's noise a straight line or a level alone would be far worse for B5 (the scatter of its
  depth is 40% against 7% with the quadratic).
- **In general, the most likely sample scatters more than the median.** Over the eight, the reported values are a median of 3.4% from the truth and the posterior medians of the same curves 0.9%. At other times of the stars the most likely of 10,000 samples scatters 1.2 to 5 times as much as the median, and for B2 to B7 it is beyond 2.5
  errors in 27 to 38% of cases, the median in 0 to 4%.

**Would the verdict have seen it? No**, and it did not. Its beta, in 10-minute bins of the folded curve, is 0.95 to 1.05 for all eight. In bins of the transit's duration within each curve beta is 3.1 for B5, but 1.4 for B2 and 1.0 for B0. What does stand out is a/R\* against the star: with 5% for the star's own error, B0 is 4.2 and B2 2.8 errors low, and the other
six are within 1.0. That is flattering, because the star here is the truth. Firefly's own rule for sub-exposures (`required_factor`, ADR 0028) asks for smearing in B0 and in none of the others, before any fit.

## What it means
- **Curves of the user's own need an exposure time.** Fix for B0; the code that smears exists (`supersample.py`), an external entry had no way to name its exposure (it has since 0.51.0, ADR 0062). By the numbers it matters only when the points are precise and about as long as the ingress. A mission for PLATO must smear.
- **Whether to report the median instead of the most likely sample is worth an ADR of its own.** (ADR 0065, the same day.) It is the largest effect over the eight, but it changes every number Firefly prints, and it was measured here on small planets with b poorly known. With B0 at +1.5% and the other seven as reported the median distance would be 2.7%, under the 3% of criterion 3; but a new run would draw the other seven again, so only a run can say.
- **Errors enlarged for red noise are not the fix.** They would change no radius, and only B5 shows an excess. A beta on the scale of the transit would have marked B5; one star is no basis for a threshold.
- **A prior from the density is not the fix either.** Smeared, it leaves B0 at +0.5 +- 0.8% and B2 at -0.1 +- 1.3%, but B5 at +5.2 +- 2.1%, with an error that is too small; without smearing B0 stays at +4.2% (least squares). It hides a wrong model.

## Decisions
- **No `plato` mission now.** Its download and file format cannot be written against anything. What a mission would need besides those exists: a passband file, and the smearing of long exposures (ADR 0028).
- **The archive's row of a planet is replaced** for the length of the run (as in ADR 0050), so that `firefly()` is used as it is.

## Expected behaviour
No change for any user.

## Verification
The truth is known. The noise is a simulation's and not PLATO's.

Not verified: no run was repeated, neither with smearing nor with another seed, so what each change does to a real fit is a prediction. The offline posterior is a sum of Gaussians over b up to 0.95; its width differs from the run's for B2 (3.8% against 2.4%) and B6 (4.0% against 6.3%), which is not explained. The most likely point found offline
is not the one the run reported for B1, B2 and B6 (for B2 +12% against +6.7%): only the statement that it wanders is supported, not its value.

## What would make this wrong
Transits put in with the catalogue's four-parameter limb darkening are fitted with the quadratic law, which can bias Rp/R\* a little; and 600 s points are fitted without smearing, since curves of the user's own have no exposure. Both are the same in the two arms.

**Corrections (2026-12-22).** "Scientific basis" says that the limb darkening prior is ten times as wide as LDTk's. It was not: external curves keep a multiplier of 1 (`ldtk_uncertainty_multiplier=1.0` in every run's `variables.txt`); offline a factor of 10 changes little. And the missing smearing is not "a little": it is the cause of B0.
