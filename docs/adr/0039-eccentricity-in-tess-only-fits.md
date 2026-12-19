# 0039: The eccentricity in TESS-only fits

- Status: **Accepted** (2026-12-19): R0, circular, built in 0.34.0 on the owner's "merge when done" after the recommendation was put to them (the owner did not name a rule); merged after the real fits below were read (2026-12-19)
- Date: 2026-12-19

## Feature
A TESS-only fit takes the eccentricity from the archive and **frees it** whenever the archive gives a non-zero value, with Gaussian priors of width `0.5 e` and `0.5 omega` (`PriorBuilder._fit_rows`). ADR 0020 (owner's choice, 2026-12-10, scope (b)) changed that only for fits with JWST, HST or external curves; the TESS-only path was left alone because it had to match the earlier TESS-only pipeline. That parity constraint was withdrawn on 2026-12-11. `config.py` still prints "a TESS-only fit takes the eccentricity from the archive, as before" and ignores `fit_eccentricity`.

What that does, in the nine real TESS-only fits of `window_cap_1217` (the ones that had an archive `e`): the fitted `e` is 0.0116 +- 0.0038 (WASP-121 b), 0.0138 +- 0.0056 (WASP-19 b), 0.0091 +- 0.0025 (WASP-4 b), 0.079 +- 0.020 (WASP-12 b), 0.036 +- 0.025 (55 Cnc e). WASP-4 b, WASP-19 b and WASP-121 b are three to four of their own errors from zero, for planets whose archive values are 0.005, 0.013 and 0.0085. ADR 0020's first point (a transit does not measure `e`; it is degenerate with the stellar density, Dawson and Johnson 2012) says a transit-only fit cannot have measured these: it is the prior and the sampler's drift in a poorly constrained corner. ADR 0037 Round 5 found that WASP-12 b's a/R\* (3.26) and i (83.97) lie outside the published ranges (2.93 to 3.07, 81.8 to 83.5) only because of this free `e`; fitted circular, offline, both are inside (a/R\* 3.02 to 3.05, i 82.9 to 83.4).

## What the dry run says (2026-12-19, `PriorBuilder(<planet>, archive='nasa', fit_eccentricity=None)` from the cache, `choose_orbit()`)
| Planet | archive e +- error | e / error | ADR 0020's rule (2.45) | the fitted e today |
|---|---|---|---|---|
| WASP-12 b | 0.0447 +- 0.0043 | 10.4 | **keeps e free** | 0.079 +- 0.020 |
| WASP-121 b | 0.0085 +- 0.0012 | 7.1 | **keeps e free** | 0.0116 +- 0.0038 |
| WASP-19 b | 0.0126 +- 0.0089 | 1.4 | fixes e = 0 | 0.0138 +- 0.0056 |
| WASP-4 b | 0.0053 +- 0.0038 | 1.4 | fixes e = 0 | 0.0091 +- 0.0025 |
| WASP-18 b | 0.0051 +- 0.0037 | 1.4 | fixes e = 0 | 0.0002 +- 0.0023 |
| 55 Cnc e | 0.05 +- 0.03 | 1.7 | fixes e = 0 | 0.036 +- 0.025 |
| WASP-43 b, TrES-3 b, HD 3167 b | 0 | | circular already | fixed at 0 |

**Extending ADR 0020's rule to TESS-only fits as it stands does not touch WASP-12 b or WASP-121 b**, the two planets where the free `e` was seen to matter. Their archive `e` is significant (it comes from other analyses, which the table does not name), and the fit then frees it with a prior 5 times wider than the archive's own error for WASP-12 b (0.022 against 0.0043). So there are two separate questions: (1) should a fit that cannot measure `e` free it at all, and (2) when it does, why is the prior wider than what the archive measured.

## Candidate rules (four arms, all fitted offline on the same curves)
- **R0, circular:** e = 0, omega = 90 for every TESS-only planet unless `fit_eccentricity=True`. (Simple; the common practice when nothing constrains `e`, ADR 0020 points 3 and 4, with errors conditional on it. Costs: a planet with a real, significant `e` gets a circular-equivalent a/R\*.)
- **R1, fixed at the archive:** e and omega fixed at the archive's values when it gives them, circular when it does not.
- **R2, today:** e free, `N(e0, 0.5 e0)`, omega free, `N(w0, 0.5 w0)`.
- **R3, ADR 0020 plus the archive's width:** the 2.45 rule fixes e = 0 when e is under 2.45 errors; otherwise e is free with `N(e0, its archive error)` and omega as in R2.

## Scientific basis
Read earlier and recorded in ADR 0020 and `docs/literature.md`: Dawson and Johnson 2012 (1203.5537, raw), Bonomo et al. 2017 (1704.00373, raw: the 2.45 sigma rule, the common practice of a circular orbit). **Not read for this ADR:** any paper on WASP-12 b's or WASP-121 b's eccentricity (the NASA table here carries no reference column for it; the archive's `e` is therefore of unknown origin). That must be read before a rule is accepted.

## Acceptance test (written before the offline fit is run)
`validation/scoreboard/ecc_offline.py` fits the capped curves of each real run (WASP-12 b, WASP-121 b, WASP-19 b, WASP-4 b, WASP-18 b, 55 Cnc e) offline, with the batman model and the per-epoch quadratic of ADR 0037 and the four arms above (the priors as penalty terms, so the arms are maximum-a-posteriori fits, not posteriors), and measures the distance of Rp/R\*, a/R\* and i from the published medians (`ps_all.csv`) in published spreads, summed over the three. R2 must reproduce the real fit's e, a/R\* and i within 3 of their errors (criterion 1, else the offline arm is not valid for that planet).
- **A rule is better than today's (R2) if** its summed distance is lower by more than 1 published spread for at least one of the six planets and not higher by more than 1 for any.
- **It is not supported if** any planet is made worse by more than 1 spread, or if no planet improves.
- Offline arms say nothing about the errors a posterior gives; any rule chosen is then checked by a real TransitFit fit of WASP-12 b and one more planet.
- The published medians of a/R\* and i come from analyses that mostly assume a circular orbit; a rule that fixes e = 0 is therefore favoured by this yardstick, and the result is read with that bias stated.

## Offline result (2026-12-19; `validation/scoreboard/ecc_offline_2026-12-19.txt`)
Summed distance from the published medians in published spreads (Rp/R\*, a/R\*, i), maximum-a-posteriori fits of each run's own capped curves. Criterion 1 (R2 reproduces the real fit within 3 errors) was met for all six.

| Planet | R0 circular | R1 archive e, omega fixed | R2 today | R3 (2.45 rule + archive width) | R0 against today |
|---|---|---|---|---|---|
| WASP-12 b | **4.02** | 8.09 | 8.06 | 7.93 | **better by 4.04** |
| WASP-121 b | 0.85 | 1.33 | 1.33 | 1.33 | no change (+0.48) |
| WASP-19 b | 3.33 | 2.61 | 2.61 | 3.33 | no change (-0.72) |
| WASP-4 b | 1.81 | 1.97 | 1.96 | 1.81 | no change (+0.15) |
| WASP-18 b | 5.05 | 4.10 | 4.06 | 5.05 | no change (-0.99) |
| 55 Cnc e | | | | | the fit itself failed (Rp/R\* 0.0114 against 0.0187, i 68.7); not read |

- **By the criteria written above, R0 (circular for every TESS-only planet) is supported, narrowly**: it improves WASP-12 b by 4.0 spreads and makes no planet worse by more than 1 (WASP-18 b by 0.99, WASP-19 b by 0.72). **R3, which is ADR 0020's rule extended with the archive's own width, is not supported: it changes WASP-12 b by 0.1 spreads** (the data, not the prior width, put e where it is). R1 changes nothing.
- **What the offline arms cannot say.** A maximum-a-posteriori fit stays at the prior (R2's e is 0.046 for WASP-12 b); the real posterior mean drifted to 0.079 +- 0.020 and a/R\* to 3.257, which the offline R2 (3.168) does not reproduce. So the offline test does not show the mechanism, only that a circular orbit puts WASP-12 b inside the published ranges and the archive's e does not.
- **The yardstick favours R0 by construction**: published a/R\* and i are mostly from circular-orbit fits. Where the published values include eccentric solutions (WASP-18 b, WASP-19 b) R0 is slightly farther.
- **R0's price**: a planet whose `e` is real (WASP-12 b's 0.0447 is 10 of its errors from zero) gets a circular-equivalent a/R\* and i, and errors conditional on a circle (ADR 0020 point 4).

## Decisions
1. **A TESS-only fit fixes e = 0 and omega = 90 whatever the archive gives, unless `fit_eccentricity=True`** (R0). Why: it is the only rule the offline test supports (WASP-12 b better by 4.0 spreads, nothing worse by more than 1); a transit alone cannot measure `e` (ADR 0020 point 1); and the archive's own value for the one planet it matters for is probably not an eccentricity at all: Yee et al. 2020 refit WASP-12 b's radial velocities, found e = 0.0317 +- 0.0087 with omega = -89.9 (+9.7, -9.2) degrees, "aligned nearly exactly with the line of sight", and judged it "a spurious result... Most likely, the orbit is circular, and the apparently nonzero eccentricity is due to an unmodeled systematic effect", a tidal bulge of the host star (read from the raw text, Section on the radial-velocity refit; Maciejewski et al. 2020 reach the same conclusion, id only).
2. **Rejected: ADR 0020's 2.45 rule alone (R3)**, because it leaves WASP-12 b and WASP-121 b free and the offline test shows it changes WASP-12 b by 0.1 spreads; **narrowing the prior to the archive's error**, same result; **fixing at the archive's value (R1)**, which does not move WASP-12 b either.
3. **Scope: TESS-only fits only** (the evidence is TESS-only). A fit with JWST, HST or other curves keeps ADR 0020's rule, which leaves a planet like WASP-12 b free there. Whether the circular default should apply to them too, for one pipeline (ADR 0029), is open and not decided here.
4. `priors()` by hand is unchanged (`transit_only=False`); `fit_eccentricity=False` says its own reason; `True` keeps the archive's priors as before. A priors file that already exists is used as it is.

## Expected behaviour
A TESS-only fit of a planet whose archive gives a non-zero `e` prints "Eccentricity fixed at 0 because a fit of transits alone cannot measure it (ADR 0039). The uncertainties assume a circular orbit. fit_eccentricity=True fits it." and the priors table holds `ecc` and `w` as fixed 0 and 90. Planets with a circular archive orbit print nothing. The TESS-only note "fit_eccentricity only applies to fits with JWST..." is gone. The a/R\* and inclination of the planets that had a free `e` change; the errors on them are now conditional on a circular orbit and smaller. Planets the archive has as circular are unaffected.

## Verification
- Unit and real-data tests (`tests/test_eccentricity.py`, on the real NASA rows of HAT-P-17 b and HAT-P-26 b): a detected eccentricity is fixed in a TESS-only build and not in a multi-mission one, `True` keeps it, `False` gives its own reason, a circular planet says nothing, `TessRetrieval` passes `transit_only=True`, and the config note is gone. Four mutations (the rule off, the ADR cited wrongly, the retrieval not saying it, the builder dropping the flag) are each caught.
- Offline MAP fits (above): independent published medians, not our own output; the limits are listed there.
- **Real fits with 0.34.0, one at a time (run folder `~/DEV/firefly-runs/ecc_1219`):** WASP-12 b (earlier 0.32.0 fit: Rp/R\* 0.11579, a/R\* 3.257 +- 0.098, i 83.97, e 0.079; published ranges 0.1119 to 0.119, 2.933 to 3.0675, 81.8 to 83.52) and WASP-4 b (earlier: Rp/R\* 0.1520, a/R\* 5.479, i 88.41, e 0.0091; published 0.1512 to 0.15495, 5.41 to 5.5313, 86.8 to 89.47). Results (0.34.0, `nlive=800`, 8 processes, no traceback, "P and t0 combined jointly" in both logs, the folded density plots read: flat residuals, beta 0.93 and 1.08), distance from the published median in published spreads (`ps_all.csv`), the earlier free-e fit in brackets:

| | Rp/R\* | a/R\* | i | summed |
|---|---|---|---|---|
| WASP-12 b (published 0.11755, 3.0195, 83.2) | 0.11581 +- 0.00023: 2.76 (2.79) | **3.0386 +- 0.022: 0.43 (5.34), inside the range 2.933 to 3.0675** | **83.18 +- 0.44: 0.05 (2.35), inside 81.8 to 83.52** | **3.24 (10.48)** |
| WASP-4 b (published 0.1524, 5.451, 88.935) | 0.1522 +- 0.0004: 0.17 (0.34) | 5.442 +- 0.037: 0.21 (0.66) | 88.35 +- 0.63: 1.36 (1.22) | 1.74 (2.22) |

- **WASP-12 b moves from outside the published ranges in a/R\* and i to inside both**, as the offline fit predicted (3.045 and 83.36). Rp/R\* is unchanged and still 2.8 spreads below the published median, but inside the published range, so the window and eccentricity are not what holds it there. **WASP-4 b improves slightly (1.74 against 2.22)**, no harm. Both used the same settings as the earlier fits (nlive 800, 8 processes); the scatter between two identical runs has not been measured, so differences under about a spread are not claimed.
- The fits ran faster (123 and 120 minutes against 244 and 204): two fewer parameters per batch. That is an observation, not a claim.
- **Not verified:** a TESS-only planet whose archive eccentricity is real (a planet with a measured eccentric orbit, for example HAT-P-17 b or HD 80606 b, were it observed by TESS) would be forced circular here; no such fit was run, and the printed line says what was done. The rule for fits with other data is unchanged and not tested for this change.
