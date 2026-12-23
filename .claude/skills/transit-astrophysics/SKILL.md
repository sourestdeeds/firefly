---
name: transit-astrophysics
description: Use when reasoning about what the numbers of a transit fit mean physically - a/R*, stellar density, impact parameter, duration, eccentricity, limb darkening, dilution, red noise, grazing transits, phase curves, an ephemeris going stale - when choosing or defending a prior, when two parameters trade against each other, when deciding what a transit or radial velocities can measure, or whether a published value is independent. Not for the steps of running and checking a Firefly run (firefly-verify-fit).
---

# Transit astrophysics: the checklist for this project

Tags: **[P id]** read in that paper's text (row in `docs/literature.md`), **[D]** derived, and checked with batman or in the snippet, **[F]** from Firefly's own runs.
Units: P in days, a as a/R\*, k = Rp/R\*, angles in degrees.

## Relations

- b = a cos i (1 - e²)/(1 + e sin ω): `utils/geometry.impact_parameter` [P 1001.2010 Eq. 7 for the circle]. A transit needs b < 1 + k; it is grazing for b > 1 - k.
- T14 = (P/π) asin[ √((1+k)² - b²) / (a sin i) ], circular: `preflight.contacts` [P 1001.2010 Eq. 14]. T23 has (1-k)².
- ρ\* = 3π a³/(G P²): the light curve measures a density, never a mass or a radius [P 1001.2010 Eq. 30].
- a from the star has a width of √((σM/3M)² + (σR/R)²): 4.5% with the floors of 5% in mass and 4.2% in radius (`star_width`) [P 2012.07957, 2209.14301; D].
- An eccentric orbit fitted as a circle gives a × (1 + e sin ω)/√(1 - e²) and the density its cube [D: 0.2% at e = 0.3].
- The eclipse is at phase 0.5 + (2/π) e cos ω [D: good to 0.0001 at e = 0.1, off by 0.0024 at e = 0.34].
- Epoch E of a linear ephemeris: σ = √(σ_T0² + E² σ_P²).

```python
import math
import numpy as np
from astropy import constants as c, units as u
from firefly.analysis.ephemeris import transit_shape
from firefly.analysis.preflight import contacts
from firefly.ephemeris_source import Ephemeris, measured_error
from firefly.prior_builder import star_width
from firefly.utils.geometry import impact_parameter

def density(P, a): return (3 * np.pi * a ** 3 / (c.G * (P * u.d) ** 2)).to_value('g/cm3')
assert round(density(0.7365474, 3.52), 2) == 1.52                 # 55 Cnc e; Kipping & Jansen (2009.12601) give 1.540 +- 0.061
assert round(contacts(transit_shape(4.0552765, 0.1457, 11.39, 87.75)), 1) == 172.5                 # minutes, WASP-39 b
assert round(impact_parameter(11.39, 87.75), 2) == 0.45
assert round(star_width(0.01, 0.01), 3) == 0.045                  # stated errors below the floors do not count
e = Ephemeris('ExoClock', 2459000., 3e-4, 3., 2e-6)               # its stated errors are inflated by 2.05
assert [round(measured_error(e, 2459000 + 3 * n), 1) for n in (0, 500, 1000)] == [0.9, 3.1, 6.0]    # minutes
```

## The degeneracy that matters: a/R\*, b and k at one duration

Duration and depth fix two numbers and the geometry has three; only the length of ingress separates them. HD 3167 b (P 0.95964, k 0.0173, T14 1.65 h), holding T14 [D]:

| b | a/R\* | i | ingress (min) | k for the same depth | density |
|---|---|---|---|---|---|
| 0.18 | 4.48 | 87.7 | 1.8 | × 1.00 | × 1.00 |
| 0.5 | 4.00 | 82.8 | 2.3 | × 1.02 | × 0.71 |
| 0.7 | 3.38 | 78.0 | 3.3 | × 1.06 | × 0.43 |
| 0.83 | 2.76 | 72.5 | 5.3 | × 1.12 | × 0.23 |

The last row is the "bad mode" of the real runs (a/R\* 2.75, i 72.4, k 0.0203; ADR 0040): **a/R\* low, i low, b high, k high, all together, and the same chi-squared.** Only a 3-minute difference in ingress of a 270 ppm transit separates them. **They are the ends of one flat valley, not two modes** (ADR 0063): the posterior of those runs is a/R\* 4.2 to 4.4 +- 0.5, and the value reported before 0.52.0 was TransitFit's highest-likelihood sample, which can be anywhere along it; now it is the median.

How it looks in a run:

- Errors of a/R\* and i large against their priors (`NARROW` in `verdict.py`): `questionable solution`.
- Two runs that disagree by more than their errors. Healthy chi-squared and beta say nothing (ADR 0049).
- The tie is broken by the star, by a sharper light curve (JWST), or not at all. A tight prior on a/R\* makes a/R\* right by construction: judge by k, b and the pull of the posterior (ADR 0051). A pull of several widths, as for 55 Cnc e, means that light curve and star disagree.
- A flat prior on density favours low b and makes k 1.6% low for the median Kepler target [P 2206.03432].

## What biases what

| Effect | Goes into | Known here |
|---|---|---|
| Fixed or wrong limb darkening | k, then b | TESS minus PHOENIX: about -0.1 in u1, +0.2 in u2 [P 2203.05661]. TransitFit samples q0 = (u1+u2)², q1 = u1/(2(u1+u2)), coupled to LDTk; no paper supports its multiplier of 10 |
| Light of another star, fraction f of the total | k × √(1-f), 2.5% low for f = 5% [D] | radius ratios that lean on TESS are 6.1% smaller than from another extraction [P 2506.19985]. What SPOC already corrects has not been established here: say so |
| Long exposure | k, a, i | 30-minute data must be integrated [P 1004.3741]; `supersample.py` |
| Red or underestimated noise | errors | beta in 10-minute bins. Too small by √X at chi-squared per point X. Inflating by beta still covered the truth in only 45 to 65% of trials for a 68% region [P 1610.01336] |
| Eclipse, ellipsoidal and phase curve in the window | k high, a low | WASP-18 b: 341 ppm eclipse and 190 ppm ellipsoidal [P 1811.06020]; k 2% high with a whole-orbit window [F, ADR 0037] |
| Grazing (b > 1 - k) | k and b run off together | only a lower limit on k is safe; the preflight depth reads 17 to 42% shallow already from b 0.64 [F, ADR 0054] |
| Flat model (b > 1 + k) | everything | not a geometry but a failed fit (ADR 0040) |

## Ephemerides

ExoClock's stated errors are 2.05 times too small and NASA's 5.17, measured on 3,944 TESS transits [F, ADR 0025]. Ask first how large the inflated error is **at the data**, then compare it with the duration: over a quarter, the transit is looked for (ADR 0060); over 10 minutes with NASA under half of it, NASA is used
(ADR 0058). HD 3167 b used to start an hour from its transit; that is not why it is reported at a/R\* 2.8, since four runs from the right time all landed at b 0.74 to 0.87 (2026-12-22, `~/DEV/firefly-runs/hd3167_1222/report.txt`). A period change needs `period_change` with its errors rescaled, not a trend in O-C against the archive's t0 (ADR 0053).

## What a transit cannot measure, and what else can

- **e and ω**: degenerate with the density [P 1203.5537]. Hence circular unless something else measured e; significant from e ≥ 2.45 σ [P 1704.00373]. The errors are then conditional on the circle.
- **Mass of either body, absolute radii, distance.** k is a ratio: Rp inherits the star's 4%.
- **Radial velocities** give K, so Mp sin i once M\* is given, and e and ω. With a transit they give the planet's gravity without any stellar mass: g = (2π/P) K √(1-e²) / ((k/a)² sin i) [D: checked for a circle]. They can mislead at small e: WASP-12 b's is probably a
  systematic effect [P 1911.09131]. TransitFit fits none; Carter et al. fitted both together [P 2407.13893]. `firefly.velocities('<planet>')` fits the public ones by themselves (ADR 0067); its errors on e can be too small.
- **An eclipse time** gives e cos ω directly: it excluded a fitted e of 0.49 for HAT-P-26 b by over 400 σ (ADR 0020).

## Is the published value independent?

- NASA's composite a/R\* is computed from its own M\* and R\*: agreement with Kepler's third law shows nothing (ADR 0027). Composite rows mix papers (TrES-2 b: 6.85 against a published 7.94, ADR 0051).
- The SPEARNET archive tables are Firefly's own fits (ADR 0020).
- ExoClock and recent NASA ephemerides may contain the TESS sectors you fit.
- Later papers take priors from earlier ones: HD 3167 b in 2604.11911 from 2209.06937, Carter's b and P from 1603.03268. Count them once.
- k depends on the band and the instrument: KELT-11 b's "10% low" was the median of other instruments; the one TESS-only fit agrees [P 2005.05153].
- Most published a/R\* and i assume a circle, so they favour a circular fit (ADR 0039).
