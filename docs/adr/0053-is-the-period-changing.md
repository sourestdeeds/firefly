# 0053: Is the period changing?

- Status: **Accepted and built** (2026-12-21, 0.41.0); acceptance test written before the code, all of it met
- Date: 2026-12-21

## Feature
Given mid-transit times, say whether a period that changes steadily (orbital decay) describes them better than a constant one, with the rate in ms per year. As a function, `firefly.period_change(epochs, times, errors)`, and in every run that times its curves (ADR 0015): the times are written to `mid_times.csv`, and a run says so if they show a change. Roadmap 2.1. Today `fit_ttv` plots O-C against the archive's t0 with a fixed period, ignores the error of that t0 and tests nothing.

## Scientific basis
**Adams et al. 2024, arXiv:2404.07339**, Eqs. 1 to 5 and Section 5.4, read in the paper's text (2026-12-21), is followed: BIC = chi-squared + k ln N with k = 2 and 3; T(E) = T0 + P E + (1/2)(dP/dE) E^2; Delta BIC = BIC_lin - BIC_quad; an omit-one test (a single time that changes Delta BIC by more than 25% is named); and the comparison repeated with all errors scaled up so that the linear fit has a reduced chi-squared of 1. Their cut of 30 is "somewhat arbitrary" in their own words.
**Ivshina and Winn 2022, arXiv:2202.03401** (abstract): "WASP-12 remains the only system for which a period change is securely detected"; their table of 8,667 literature and TESS times (CC-BY, Zenodo 5904270) is the test data. **Wong et al. 2022, arXiv:2201.08370** (abstract): WASP-12 b at -29.81 +- 0.94 ms/yr. **Garai et al. 2021, arXiv:2110.04761** (abstract): WASP-43 b -0.6 +- 1.2 ms/yr.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The grade is made on the **rescaled** Delta BIC, the smallest left by omitting any one time: `changing` above 30, `possible` 10 to 30, otherwise `constant` | One wrong literature time with a small error makes a false detection (Adams et al., CoRoT-2 b and WASP-19 b); the lowest value over the omit-one tests cannot rest on one point | The nominal Delta BIC (WASP-19 b passes it) |
| Errors are only ever scaled up | As the paper | |
| Fewer than 5 times or 3 distinct epochs: no answer | The quadratic has 3 parameters | |
| The function takes times and gives numbers; it fetches nothing | Literature tables mix time systems and hold errors, which need a person | Downloading the table for the user |
| Precession and sinusoids are left out | Each needs its own false-alarm test, and over a short span precession looks like decay (Adams et al. do not fit them) | Claiming decay: the words are "the period is changing", not why |

## Acceptance test (written before the code)
1. **WASP-12 b** (Ivshina & Winn's times): `changing`, with a rate within 3 combined sigma of -29.81 +- 0.94 ms/yr.
2. **WASP-43 b**: `constant`, the rate within 3 combined sigma of zero.
3. **False alarms:** constant orbits simulated at the epochs and errors of every system in the table with 10 or more times, 20 each: `changing` in none of them and `possible` in under 1%.
4. **Recovery:** a change put into WASP-43 b's real times is found (`changing`), and the rate comes back within 3 sigma, once it is 10 times the error of the rate.
5. **The whole table:** the systems graded `changing` are listed. Expected: WASP-12 b, and any other is looked into, since the paper calls it the only secure one.
6. One planted error of 5 minutes with a small error bar in a constant system does not give `changing`.

## Expected behaviour
A run says nothing about a constant period; `mid_times.csv` is in its folder and zip. No prior and no fit uses the result.

## Results (2026-12-21; `validation/timing/period_change_2026-12-21.txt`)
8,304 single-transit times of 322 systems, 232 with 10 or more.
1. **Met.** WASP-12 b: `changing`, -29.0 +- 2.8 ms/yr against the published -29.81 +- 0.94 (partly the same times). Delta BIC 515, 106 rescaled, 103 without any one time.
2. **Met.** WASP-43 b: `constant`, +1.3 +- 1.3 ms/yr.
3. **Met.** 4,640 simulated constant orbits: all `constant`.
4. **Met.** +12.8 ms/yr put into WASP-43 b's times is found as +12.8 +- 1.7; at half that it is `possible`.
5. **Met.** WASP-12 b is the only one of the 232 graded `changing`. `possible`: WASP-4 b, WASP-121 b (a published T0 among its times, as Adams et al. note) and Kepler-448 b (known for its companion). Sixteen more pass a nominal Delta BIC of 30 and are `constant` once the errors are scaled.
6. **Met.** A planted 5-minute error with a small error bar: 0 of 232 `changing`.

**On Firefly's own TESS mid-times** (`firefly_tess_times_2026-12-21.txt`, six saved runs): WASP-12 b -23.6 +- 15.2 ms/yr, `constant`: in agreement with the decay, and 3.9 years of TESS alone do not show it. WASP-43 b, WASP-18 b, WASP-121 b, WASP-19 b and TrES-3 b: `constant`, within 1 error of zero.

**Its cost:** the errors are scaled with the constant period's misfit, so a real change inflates the error of its own rate (2.8 against 0.94 ms/yr). The grade is cautious, and the rate should be taken from a dedicated fit.
