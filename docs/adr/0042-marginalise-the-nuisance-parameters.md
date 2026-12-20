# 0042: Marginalise the per-curve level and baseline out of the sampler: a prototype and its test

- Status: **Proposed** (2026-12-20): a prototype outside the package, with its test written before it was run; nothing in Firefly changes. **Run 2026-12-20: A, B and C met; D not met (inclination) and E not met as written (one comparison); see Results**
- Date: 2026-12-20

## Feature
TransitFit samples, for every light curve, a normalisation constant and the coefficients of a detrending polynomial, next to the five to seven parameters that describe the planet. Given the planet's parameters θ those nuisance parameters enter the model **linearly**, with Gaussian noise, so they can be integrated out analytically. The prototype samples only θ (P, t0, a/R\*, i, Rp/R\*, and the two limb-darkening parameters) and does the rest in closed form inside the likelihood.

Why try it (ADR 0040, 0031, 0034, 0039):
1. The failures of the unbounded fits (a flat model with wrong-level curves) arise because the sampler must find a needle in the normalisation constant's prior: a nuisance parameter that need not be sampled at all.
2. TransitFit's batches have 17 to 35 parameters and its folded stage holds the stage-one baselines fixed, so the quoted errors ignore the baseline's uncertainty. A single joint fit over all curves would have 7 parameters and would propagate it.
3. Nested sampling cost grows steeply with dimension (O(d^2) to O(d^3), Buchner arXiv:2101.09675, read 2026-12-19).
This replaces the UltraNest experiment of ADR 0041 as the first thing to try (owner, 2026-12-20); ADR 0041 is not withdrawn, only not run first.

## The model (read from the installed TransitFit 4.3.0, `detrending_funcs.py`, `_likelihood.py`)
For one curve with times t, flux f, errors sigma, TransitFit forms `D = f - sum_j a_j tau^j` (j = 1..order, tau = t minus the conjunction nearest the middle of the curve, so the polynomial has no constant term and no effect at mid-transit), multiplies D and the errors by `norm`, and compares with the transit model m(theta): `chi2 = sum (m - norm D)^2 / (norm sigma)^2 = sum (D - m/norm)^2 / sigma^2`. With L = 1/norm this is **`f = L m(theta) + sum_j a_j tau^j`**, linear in c = (L, a_1, ..., a_k). TransitFit's likelihood is `-chi2/2` (with a log term only when its error scaling is on).

## The marginal likelihood
For Gaussian errors (covariance C, diagonal here) and the design matrix A(theta) = [m, tau, tau^2, ...], with flat priors on c,
`ln L_marg(theta) = -1/2 chi2_min(theta) - 1/2 ln |A^T C^-1 A| + const`,
where chi2_min is the weighted least-squares residual. **The second term depends on theta through m, so least squares alone is a profile likelihood, not the marginal; the prototype includes it.** One shared error scale s (sigma -> s sigma) is an optional extra parameter with a log-uniform prior; TransitFit's TESS-only path has no jitter, so the agreement arms fix s = 1.

## What differs from TransitFit, on purpose
- Priors on the nuisance parameters are flat and unbounded (TransitFit: uniform on `norm` over 0.5/max to 1.5/min and on each a_j within +-limits). Immaterial where the data fix them (precise photometry); stated because it is not identical.
- The flat-model penalty (1e7 per curve) is not needed and not used.
- One joint fit of all curves, not batches then a fold: baseline uncertainty reaches the planet parameters, so **errors are expected to be larger than TransitFit's folded errors**.
- Limb darkening: q0 and q1 uniform on (0, 1) (Kipping), not TransitFit's coupled LDTk likelihood. Eccentricity fixed at 0 (ADR 0039). Priors for P, t0, a, i, Rp/R\* are the run's own `Priors.csv`.
- The reported value is the posterior median with its 16th and 84th percentiles; TransitFit reports the **highest-likelihood sample** (ADR 0031), so the two differ even for identical posteriors. The maximum-likelihood sample is printed as well.

## Scientific basis
Marginalising linear nuisance parameters in a Gaussian likelihood is standard and exact; **no paper was read for it and none is cited**: the result above is derived here and checked numerically (acceptance test A). The TransitFit model form is from its source. Not read: papers that use the technique in transit fitting. Limits of the idea: it needs Gaussian white noise (chi-squared per point is 2.5 for 55 Cnc e in TransitFit's TESS-only fits, so the errors are too small or the noise correlated, which marginalisation does not fix), and a polynomial baseline unbounded in size can in principle absorb part of a shallow transit (TransitFit's bounds limited that; here only the zero-at-mid-transit form does).

## Acceptance test (written before anything is run)
Prototype in `validation/marginal/`; each fit is `dynesty` with `nlive` 500 on the 0.34.2 snapshot's split curves (the curves of the saved runs: no new download), the run's own priors, circular orbit.
- **A. The mathematics.** On random small problems the closed form agrees with numerical integration over c to a relative 1e-6 in the likelihood ratio between two theta values, and **differs from the profile likelihood** (so the determinant matters). Unit tests.
- **B. Agreement where TransitFit works** (WASP-4 b and WASP-12 b with the circular 0.34.0 fits of `ecc_1219`, WASP-39 b): the posterior median of Rp/R\*, a/R\* and i is within the larger of one combined sigma and the spread of TransitFit's repeated runs (about 0.5 sigma for WASP-39 b, the only planet with measured repeats).
- **C. The hard cases.** HD 3167 b (22 curves), three fits with different random seeds: **all three inside the published ranges for Rp/R\*, a/R\* and i** (TransitFit: one of three). 55 Cnc e (122 curves): a transit is found (b below 1 + Rp/R\*) with no bound on anything; its a/R\* and i are reported against the published values and not judged, since TransitFit's own bounded fit leaves them unexplained.
- **D. Calibration (injection and recovery).** Twenty synthetic data sets built on the real times and errors of the 22 HD 3167 b curves, with a known planet near its published values, a random per-curve level (+-3%) and random quadratic baselines, and noise at the stated errors: **the 68% interval of Rp/R\*, a/R\* and i each contains the truth in 9 to 18 of the 20** (a binomial range of 68% about two standard deviations wide) and the median of (truth - posterior median)/sigma lies within +-0.5.
- **E. Errors.** On the planets of B, the marginalised errors are not smaller than TransitFit's (a prediction that can fail; if it fails the reason is looked for before anything is claimed).
- **F. Cost** (not a pass/fail): wall time of each fit, with the number of processes and the load on the machine said.
**Wrong if:** A fails (the code is wrong); B fails on a planet where TransitFit is known to agree with the literature; or D falls outside its range (the errors are not calibrated and the idea does not deliver what it was meant to). A partial result is reported as it is, with which of the 5-to-7 parameters is off.

## Decisions
None. The test did not pass in full (D), so no second ADR proposing a `sampler='marginal'` option is written; the prototype is not wired into `firefly()`. See "What the results leave open".

## Expected behaviour
For the user, nothing yet. Prototype scripts run from a scratch folder and write a posterior summary and a corner-style table.

## Verification
By the tests above: A is mathematics and a numerical check; B and C use published values and the saved TransitFit runs (independent data and regression); D uses synthetic data with known truth.

## Results (2026-12-20)
What ran: the prototype of `validation/marginal/` (merged with this record), `dynesty` with `nlive` 500, on the split curves of saved 0.34.2 runs, each priors file the run's own, circular orbit, seven parameters (P, t0, a/R\*, i, Rp/R\*, q0, q1). Raw output is in `~/DEV/firefly-runs/marginal_1220/` (`*.txt`, `*.json`, `injection.json`, `injection.log`, `status.txt`). The posterior is the median with its 16th and 84th percentiles; the "error" in a comparison is half that interval, and TransitFit's is its reported error on the highest-likelihood sample. "Published range" is the minimum to maximum of the published values of the NASA table (`ps_all.csv`, the logic of `validation/scoreboard/norm_arms.py`), with the number of published values in brackets. A "combined sigma" is the two errors added in quadrature. **Every fit ran niced (`nice -n 10`) on one process, beside the B5 queue (the load average was about 7), so the times are not clean.**

### A. The mathematics: met
`tests/test_marginal.py`, 4 tests, pass: the closed form is the integral over the nuisance parameters up to a constant; the profile likelihood differs from the marginal by a determinant term; the vectorised likelihood equals a curve-by-curve loop; a planet that misses the star gives a finite flat-model likelihood worse than a real transit. **The finding, as the test states it**: the determinant term varies with theta but moves by under 0.1 across Rp/R\* from 0.02 to 0.4, against chi-squared differences of 10^4 and more, so **the profile likelihood would give almost the same posterior as the marginal**. The idea works because the nuisance parameters are removed from the sampler, not because the determinant matters in practice.

### B. Agreement where TransitFit works: met
| Planet (curves) | Parameter | Marginalised | TransitFit | Difference | Published range |
|---|---|---|---|---|---|
| WASP-4 b (126) | Rp/R\* | 0.15211 ± 0.00080 | 0.15220 ± 0.00040 | -0.10 combined sigma | 0.1512 to 0.15495 (8): inside |
| | a/R\* | 5.441 ± 0.040 | 5.442 ± 0.037 | -0.02 | 5.41 to 5.531 (11): inside |
| | i | 88.37 ± 0.75 | 88.35 ± 0.63 | +0.02 | 86.8 to 89.47 (14): inside |
| WASP-12 b (121) | Rp/R\* | 0.11618 ± 0.00043 | 0.11581 ± 0.00023 | +0.75 | 0.1119 to 0.119 (6): inside |
| | a/R\* | 3.026 ± 0.024 | 3.039 ± 0.022 | -0.40 | 2.933 to 3.0675 (6): inside |
| | i | 82.84 ± 0.51 | 83.18 ± 0.44 | -0.51 | 81.8 to 83.52 (10): inside |
| WASP-39 b (8) | Rp/R\* | 0.14366 ± 0.00218 | 0.14208 ± 0.00104 | +0.65 | 0.1424 to 0.1457 (3): inside |
| | a/R\* | 11.401 ± 0.289 | 11.484 ± 0.301 | -0.20 | 11.32 to 11.55 (5): inside |
| | i | 87.695 ± 0.338 | 87.850 ± 0.338 | -0.32 | 87.32 to 87.93 (8): inside |

All nine differences are within one combined sigma, which is the criterion as written (the alternative bound, the spread of TransitFit's repeats, was not needed). WASP-4 b and WASP-12 b are the circular 0.34.0 fits of `ecc_1219`; WASP-39 b is the `D5` run of `shallow_1219` (TESS only, 8 curves). For WASP-12 b, WASP-4 b and WASP-39 b no run found a flat model (the share of the posterior with b above 1 + Rp/R\* is 0).

### C. The hard cases: met for HD 3167 b; 55 Cnc e reported, not judged
**HD 3167 b** (22 curves, 4,379 points), three seeds. Published ranges: Rp/R\* 0.01692 to 0.0183 (10 values), a/R\* 4.082 to 4.70 (8), i 83.4 to 90.2 (8). TransitFit's saved run (the one in the right mode, a/R\* 4.62 and i 88.06) is the comparison.

| Seed | Rp/R\* | a/R\* | i (deg) | b |
|---|---|---|---|---|
| 1 | 0.01800 ± 0.00068 | 4.43 ± 0.50 | 85.6 ± 4.2 | 0.35 |
| 2 | 0.01800 ± 0.00064 | 4.46 ± 0.45 | 85.7 ± 3.5 | 0.34 |
| 3 | 0.01804 ± 0.00071 | 4.35 ± 0.47 | 85.0 ± 3.8 | 0.38 |
| TransitFit | 0.01779 ± 0.00066 | 4.62 ± 0.44 | 88.06 ± 3.86 | |

**All three seeds are inside all three published ranges (TransitFit's unbounded runs: one of three), no seed put any posterior mass above b = 1 + Rp/R\*, and the three seeds agree with each other** (medians within 0.11 in a/R\*, 0.7 degrees in i, 4e-5 in Rp/R\*). Two cautions. The posteriors are wide, so for a/R\* and i "inside the published range" is a weak test: the interval is about as wide as the range. And the marginalised inclination sits 0.4 to 0.6 combined sigma below TransitFit's (85 to 86 degrees against 88), the offset that D then examines. (Seed 1 was run in an earlier invocation, so it has a json file and no text file.)

**55 Cnc e** (122 curves, 19,097 points, one seed): a transit is found with no bound on anything (b 0.70, posterior mass above 1 + Rp/R\* is 0; TransitFit's unbounded runs of ADR 0040 failed here). Rp/R\* 0.01908 ± 0.00020 (published 0.01802 to 0.0202, 10 values, inside), **a/R\* 2.79 ± 0.11 (published 3.47 to 3.61, 7 values: outside) and i 75.5 ± 1.4 (published 83 to 90.36, 10: outside)**. TransitFit's bounded fit gave 2.61 ± 0.10 and 73.3 ± 1.3, so the marginalised fit lands on **the same wrong geometry** (1.2 combined sigma from it). Not judged, as written. What it shows: the unexplained geometry of 55 Cnc e is not caused by sampling the level and baseline of each curve, since it persists when they are integrated out; what does cause it is not shown by these runs.

### D. Calibration (injection and recovery): not met, for the inclination
Twenty synthetic data sets on the real times and errors of the 22 HD 3167 b curves (truth: Rp/R\* 0.0173, a/R\* 4.48, i 87.7 so b 0.18, q0 0.34, q1 0.30; a random level of 0.97 to 1.03 and a random quadratic baseline per curve; noise at the stated errors), each fitted with the same priors as the real run.

| Parameter | Truth inside the 68% interval | Criterion (9 to 18 of 20) | Median of (truth - median)/sigma | Criterion (within ±0.5) | Posterior medians below the truth |
|---|---|---|---|---|---|
| Rp/R\* | 15 | met | +0.01 | met | 10 of 20 |
| a/R\* | 14 | met | +0.499 | met, by 0.001 | 20 of 20 |
| i | **20** | **not met** | **+0.53** | **not met** | 20 of 20 |

So, as written, **D fails for the inclination on both counts**, and a/R\* passes with no margin. Reading the numbers (not a test of a cause): the inclination intervals are too wide rather than too narrow (20 of 20 against about 14 expected), and **the median of the marginal posterior of a/R\* and of i is below the truth in every one of the 20 sets**, by about 0.5 sigma, while the maximum-likelihood sample is below it in 12 and 11 of 20 (scattered about the truth). The offset is therefore in what is reported (the median of a skewed marginal), not in a biased likelihood. A likely reason, **not tested here**, is the shape of the a/R\*, i and b degeneracy for a shallow transit near b = 0: i cannot exceed 90 degrees, so the marginal in i has a long tail towards low values and its median sits below a truth of 87.7. One planet's geometry, one truth and one `nlive` were tried; nothing here says how D behaves for another planet.

### E. Errors: not met as written, by one comparison
Ratio of the marginalised error to TransitFit's, on the planets of B: WASP-4 b 2.03 (Rp/R\*), 1.08 (a/R\*), 1.20 (i); WASP-12 b 1.86, 1.08, 1.14; WASP-39 b 2.10, **0.96**, 1.00. Eight of the nine are not smaller, and the Rp/R\* errors are about twice as large, as predicted (the baseline's uncertainty now reaches Rp/R\*). **The a/R\* error of WASP-39 b is 4% smaller than TransitFit's, which fails "not smaller" as written**; the difference is small beside the way the two errors are defined (a percentile interval of a posterior against the error of the highest-likelihood sample) and 8 curves is the smallest data set, but it is recorded as not met. HD 3167 b (0.91 to 1.15) and 55 Cnc e (1.06 to 1.14) were not in the criterion.

### F. Cost (not pass or fail)
One process, niced, beside the B5 queue, so **not a clean timing**: HD 3167 b (22 curves, 4,379 points) 135 to 145 s per fit; WASP-39 b (8 curves, 5,824 points) 240 s; 55 Cnc e (122 curves, 19,097 points) 1,162 s; WASP-4 b (126 curves, 35,069 points) 1,757 s; WASP-12 b (121 curves, 32,200 points) 2,163 s; 0.5 to 1.1 million likelihood calls each. For WASP-4 b TransitFit took 1 h 41 min for the batches and 8 min for the folded stage, on 8 processes (not niced, not measured under the same load). The injection run's time was not recorded. **No speed-up is claimed**: the two are not comparable runs, and the likelihood here is vectorised by the prototype and not by TransitFit.

### Against "Wrong if"
A did not fail; B did not fail; D fell outside its range, **for one of the three parameters (the inclination)**, which the ADR's rule treats as "a partial result, reported with which parameter is off". By the ADR's own words the errors are not shown to be calibrated; they are not shown to be too small either (the inclination intervals over-cover).

### What the results leave open
Not decisions. (1) Whether the inclination median is the right thing to report for a shallow planet, or whether the posterior's mode, its maximum-likelihood sample or the impact parameter should be (the injection data are in `injection.json` and can be re-read for each without new runs). (2) Whether D holds for a deep planet (a repeat of the injection on WASP-4 b's curves would show it, at about 30 minutes a fit). (3) The 55 Cnc e geometry, which two samplers with different treatments of the nuisance parameters both put at the same wrong place. The prototype is not wired into `firefly()`, and no `sampler='marginal'` option is proposed on these runs.
