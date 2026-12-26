# 0051: The width of the prior on a/R\* from the star

- Status: **Accepted as an option, not as a default** (2026-12-22: criterion 1 not met, 2 not met, 3 met, 4 half met); acceptance test written before the code and the runs; built as an option, off by default. (0050 is kept for injection and recovery, which ADR 0049 names.)
- Date: 2026-12-21

## Feature
`a_prior_width='star'`: the Gaussian prior on the semi-major axis is centred on Kepler's third law for the host's mass, and is as wide as the host is uncertain, in place of 20% of the archive's value. For a shallow planet the light curve hardly separates a small a/R\* with a large impact parameter from the reverse (55 Cnc e, HD 3167 b), and the published fits settle it with the star.

## Scientific basis
Passages read in the papers' own text (2026-12-21; rows in `docs/literature.md`):
- **Tayar et al. 2020, arXiv:2012.07957**: systematic floors "∼4% in radius" and "of order ∼5% in mass" for solar-type hosts. **Eastman et al. 2022, arXiv:2209.14301**, abstract: "4.2% radius" floor; Section 3.1: for eccentric orbits the duration does not translate directly into a/R\*.
- **Zhao et al. 2022, arXiv:2212.03953** (55 Cnc e: Gaussian priors on stellar mass and radius) and **Bourrier et al. 2022, arXiv:2209.06937** (HD 3167 b: "a normal prior on the stellar density"): the published precedents for these two planets.
- The present 20% has no published source (ADR 0026, 0027). ADR 0027 tested the *centre* and found the star's no better than the archive's; it did not test the width.

**Offline check of the width** (`validation/priors/star_width_check.py`, NASA `ps` table of 2026-12-21). The star of the default row against the best measured a/R\* of another paper, in the two errors combined, for e < 0.05 and without the KOI tables: 371 planets whose a/R\* is measured to 5% lie within 1, 2 and 3 widths in **82%, 94% and 96%** of cases (a Gaussian: 68, 95, 99.7), with a median difference of 2.5%. So the width is not too narrow for most, and about 4% of planets lie far outside it. With every published value taken as exact it looks far too narrow (43, 62, 74%): most of those are shallow Kepler planets whose own a/R\* is poorly measured. **Partly circular:** some of the published fits used the star themselves.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Width = sqrt((sigma_M / 3M)^2 + (sigma_R / R)^2), with sigma_M/M not under 5% and sigma_R/R not under 4.2% | Kepler's third law; the floors are published | The stated errors alone (1.2% for 55 Cnc e, 0.6% for WASP-121 b) |
| Add the archive's eccentricity in quadrature when the fit's orbit is circular | A circular fit of an eccentric orbit moves a/R\* by about e; offline this takes the 325 planets with e of 0.05 or more from 46, 62 and 74% to 74, 91 and 94% (targets taken as exact) | Leaving eccentric planets out |
| Centre = Kepler's third law with the archive's stellar mass; the archive's a if there is no mass | So that centre and width describe the same star | The archive's a always |
| Never wider than 20% | It is to add information, not remove it | |
| A value of `a_prior_width`, off by default | The owner decides defaults on evidence | A new argument |

## Acceptance test (written before the code and the runs)
All on a frozen snapshot, nlive 800, nprocs 8, `seed=None`, TESS alone. **A tight prior makes a/R\* look right by itself, so a/R\* is not the test.** The tests are the quantities the prior does not set, and whether the light curve objects.
1. **HD 3167 b, three runs.** Met if in all three Rp/R\* lies in the published range (0.0169 to 0.0183; its bad mode gives 0.0201 to 0.0203) and b is under 0.5.
2. **55 Cnc e, two runs, with ADR 0040's bound** (without it no transit is found). Compared with D5 (a/R\* 2.61, Rp/R\* 0.01956). Met if Rp/R\* moves into 0.0180 to 0.0187 (the two published TESS fits give 0.0180 and 0.0181) and chi-squared per point does not rise by more than 1%. **If the posterior on a/R\* ends more than 2 widths from the centre the light curve objects, and the prior is reported as hiding a problem and not as solving it**, whatever Rp/R\* does.
3. **No harm: WASP-39 b, WASP-43 b, WASP-4 b (against the ADR 0047 controls) and WASP-18 b** (against `window_cap_1217/WASP-18_b_1`; its star is 1.4 widths from the published a/R\*, so it is the likeliest to be pulled). Met if Rp/R\*, a/R\* and i are each within 2 combined sigma of the control and no posterior is more than 2 widths from the centre.
4. The dry run with the option off shows 0 differences; with it on, only the row of `a`.

**If 1 and 3 are met** the option is proposed as the default for a scoreboard run (ADR 0023), which decides. If 3 fails for WASP-18 b alone, the width is too narrow for it and the option stays an option.

## Expected behaviour
`a prior from the star: a = 0.01544 AU +- 4.5% (Kepler's third law; mass 0.905 +- 5.0%, radius 0.943 +- 4.2% ...)`.

## What would make this wrong
- A host whose mass or radius is wrong pulls the fit to a wrong geometry with small errors: about 4% of planets by the offline check. The verdict (ADR 0049) warns when a posterior ends over 2 widths from the centre, which is the sign of it.
- Results are then not independent of the star: a stellar density cannot be read back from such a fit.

## Results of the fits (2026-12-22; nine runs of 0.39.0, no tracebacks)
| Run | Rp/R\* | a/R\* | b | Widths from the prior's centre | Chi-squared per point |
|---|---|---|---|---|---|
| HD 3167 b, three | 0.01811, 0.01768, 0.01726 (+- 0.0004) | 4.06, 4.76, 4.66 | **0.53**, 0.15, 0.13 | 2.1, 1.4, 0.9 | 1.62 each |
| 55 Cnc e, two | **0.01919, 0.01924** (+- 0.0001) | 2.79, 2.78 | 0.70, 0.70 | **3.1, 3.1** | 2.56 each (2.57 without) |
| WASP-39 b | 0.1422 | 11.53 | 0.42 | 0.9 | 0.92 |
| WASP-4 b | 0.1523 | 5.43 | 0.17 | 0.1 | 0.92 |
| WASP-43 b | 0.1583 | 4.82 | 0.67 | 0.7 | 0.96 |
| WASP-18 b | 0.0975 | 3.49 | 0.36 | 0.9 | 1.23 |

1. **Not met.** Rp/R\* is in the range in all three, b is under 0.5 in two and 0.53 in the first. These fits also started an hour from the transit (ADR 0058), which was not known when the criterion was written.
2. **Not met.** Rp/R\* stays above 0.0187 and the posterior ends 3.1 widths from the centre: the light curve objects, and as written above the prior is reported as hiding a problem of 55 Cnc e and not as solving it.
3. **Met.** The four planets that were right are within 0.7 combined sigma of their controls in Rp/R\*, a/R\* and i, and none is more than 0.9 widths from the centre.
So the condition for proposing it as the default (1 and 3) is not fulfilled.

## Results of criterion 4 (2026-12-21)
**4. Half met.** Option off (0.40.0 against 0.37.0): 0 differences in four settings and a joint fit. Option on: **not met as written** ("only the row of `a`"). P and t0 move as well, because the mid-times are measured with a transit shape that uses a/R\*, so the data ephemeris comes out at a neighbouring reference epoch. WASP-4 b and WASP-43 b: the same period to 3e-9 d, and the same line. TrES-2 b: P moves by 1.7e-7 d (0.4 of its error), its error halves and one more curve is kept. The criterion overlooked that step; nothing else changed.

## What the injections add (2026-12-26, criterion 4 of ADR 0050: met)
On the same 96 injections b is within 0.2 of the truth in 96% of the fits with the star's prior and 86% without; by the medians a run reports, 96 and 93%. The fit is nearer to the truth in 57 of 96 for Rp/R\*, 64 for a/R\* and 56 for b, and its errors are 7 to 11% smaller without holding the truth less often. HD 3167 b's Rp/R\* is still too large, by 4% in place of 5%. The caveat written beforehand holds: a/R\* was drawn from this very width, so this says what the prior does when the star is right. **It stays an option:** criteria 1 and 2 above were not met, and the gain in what is reported is small.

**Seen on the way:** for TrES-2 b the archive's a and stellar radius give a/R\* 6.85 (its composite row mixes papers), the star's mass and radius 7.61; the published median is 7.94.
