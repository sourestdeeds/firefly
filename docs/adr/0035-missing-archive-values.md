# 0035: Priors for a planet whose archive row lacks an inclination or a semi-major axis

- Status: **Accepted** (2026-12-16); no fit of a planet with derived priors has been run yet (see "What would make this wrong")
- Date: 2026-12-16

## Feature
847 of the 5,169 planets in the NASA table that have a period and a mid-time (16%) lack an inclination (587), a semi-major axis (448), a planet radius or a stellar radius.
Firefly gave such a planet a blank prior row and stopped at the priors prompt, so `firefly('<planet>')` could not run from the name alone (the goal in CLAUDE.md).
Now, **only where the archive has no value**, the missing value is derived and the priors file says so:
1. **a** from Kepler's third law, a = (M P^2)^(1/3) (AU, solar masses, years), the planet's mass ignored. Needs the stellar mass.
2. **inclination** from the archive's stated transit duration, for a circular orbit (Winn 2010, Eq. 14, inverted for b), with a from the archive or from (1).
   Prior: Gaussian at the derived value, 3 degrees wide (the floor of ADR 0026).
3. if there is no stated duration, or the duration is longer than a central transit allows (no impact parameter exists), the **population**: a Gaussian at 88.7 degrees, 5 degrees wide.
A planet that has every value is untouched. A planet still missing something after this (no stellar mass, no planet radius) stops at the prompt, which now names the parameter.

## Scientific basis
- **Winn, "Transits and Occultations", arXiv:1001.2010, read in the raw PDF text (2026-12-16): Eq. 14** (T_tot = (P/pi) asin[(R*/a) sqrt((1+k)^2 - b^2) / sin i], circular orbit), **Eq. 7**
  (b = a cos i / R* for e = 0) and **Eq. 30** (the stellar density from a/R*, "derived from Kepler's third law (Seager & Mallen-Ornelas 2003)"). Inverting Eq. 14 for b is algebra: with
  s = sin(pi T/P) and A = a/R*, b^2 = ((1+k)^2 - A^2 s^2) / (1 - s^2) and cos i = b/A.
- **Nothing published gives a width for these priors**; the widths are chosen from the measurements below (`validation/priors/missing_values.py`, output `missing_values_2026-12-16.txt`).
  The population centre and width come from the archived inclinations themselves, which is the roadmap's rule (learn rules from populations).

## Acceptance test (written before the code)
**Measured first on the NASA table (2026-12-16)**, on planets that have both the derived and the archived value:
- a from Kepler's third law against the archived a (5,626 planets): median ratio 0.9999, 16th to 84th percentile 0.985 to 1.017, within 5% for 89.3%, within 20% for 98.6%.
- inclination from the duration against the archived inclination (4,409 planets with the inputs, 3,496 derivable): median -0.13 degrees, 16th to 84th -1.46 to +0.66, robust sd 0.75,
  within 3 degrees for 90.5%, beyond 10 degrees for 0.7%. 913 have no b (a duration longer than a central transit).
- population: archived inclinations of 4,582 planets have median 88.73 and 16th to 84th 85.81 to 89.83; a Gaussian of 5 degrees at 88.7 covers 90.2% of them within one sigma below and 95.5% within two.
**These agreements are in-sample and not independent:** many archived values were themselves derived this way, so they show that the method reproduces the archive, not that it measures the planet.

**Right if:** (1) every planet with all its values gets exactly the priors it got before; (2) for real archive rows that lack a value, the derived values equal the formulas above and the
note says where each came from; (3) a row that cannot be completed still stops at the prompt and names the parameter; (4) nothing is derived for the SPEARNET archive (its rows hold fitted values).
**Wrong if:** any of those fails. **Not tested here, and the real test:** a fit of a planet that lacked an inclination, compared with its published inclination once one exists.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Derive only what is missing | The 14 scoreboard planets and everything that ran before are unchanged | Re-deriving every value |
| Width 3 degrees on a derived inclination | The measured scatter is 0.75 degrees (robust) but 9.5% are beyond 3: the floor of ADR 0026 held 94.9% of published solutions | 20% of the value (17 degrees), which says nothing about a centre that is known to a degree |
| Population 88.7 +- 5 for the rest | The only data-driven centre and width; 95.5% within two sigma | A wide uniform prior (TransitFit has no b prior) |
| The 20% width on a is unchanged | The derived a is good to 2% but the width is the archive's, ADR 0027 | A tighter prior on a derived value |
| Say so in the priors output | "Every default prints what it chose and why" (roadmap) | Deriving silently |

## Expected behaviour
For TOI-1442 b (no inclination, a duration of 0.60 h): `Inclination 8x.x degrees derived from the stated transit duration (Winn 2010, Eq. 14; ADR 0035), prior 3 degrees wide.`
For HD 90156 b (no duration): `Inclination 88.7 degrees from the population of archived inclinations (5 degrees wide; ADR 0035): the archive has none and no transit duration.`
For a planet with no a: `a = 0.0x AU from Kepler's third law (stellar mass 0.xx, period x.x d; ADR 0035).`

## Verification
Unit tests on six real NASA rows (`tests/fixtures/nasa_missing_rows.csv`): one of each case, plus a complete row as the control. The study script, in-sample as said. No fit.

## What would make this wrong
A planet whose true inclination is far from the derived one (the 9.5% beyond 3 degrees, 0.7% beyond 10): a 3-degree prior would pull the fit. There is no run-time warning for that yet
(`inclination_warning`, ADR 0026, runs only with `inclination_prior='scatter'`). The first fits of derived-value planets should be read for it. For the population fallback, a planet with a true
inclination below 80 degrees (3.6% of the archive) would be pulled up.
