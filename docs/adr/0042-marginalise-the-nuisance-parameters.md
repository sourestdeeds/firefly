# 0042: Marginalise the per-curve level and baseline out of the sampler: a prototype and its test

- Status: **Proposed** (2026-12-20): a prototype outside the package, with its test written before it was run; nothing in Firefly changes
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
None yet. If the test passes, a second ADR proposes a `sampler='marginal'` option (or a default) with the integration into `Retrieval`, the output files and the plots; the prototype is not wired into `firefly()`.

## Expected behaviour
For the user, nothing yet. Prototype scripts run from a scratch folder and write a posterior summary and a corner-style table.

## Verification
By the tests above: A is mathematics and a numerical check; B and C use published values and the saved TransitFit runs (independent data and regression); D uses synthetic data with known truth.
