# 0059: Firefly on simulated PLATO light curves

- Status: Proposed (an experiment; no code of the package changes)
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

## Decisions
- **No `plato` mission now.** Its download and file format cannot be written against anything. What a mission would need besides those exists: a passband file, and the smearing of long exposures (ADR 0028).
- **The archive's row of a planet is replaced** for the length of the run (as in ADR 0050), so that `firefly()` is used as it is.

## Expected behaviour
No change for any user.

## Verification
The truth is known. The noise is a simulation's and not PLATO's.

## What would make this wrong
Transits put in with the catalogue's four-parameter limb darkening are fitted with the quadratic law, which can bias Rp/R\* a little; and 600 s points are fitted without smearing, since curves of the user's own have no exposure. Both are the same in the two arms.
