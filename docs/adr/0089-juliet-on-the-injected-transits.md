# 0089: Juliet on the injected transits, to see whether its errors are honest

- Status: Rejected (2026-12-31): none of the three criteria met
- Date: 2026-12-31

## Feature
Firefly's errors of Rp/R\* are too small by about a quarter (ADR 0050). juliet (Espinoza, Kossakowski & Brahm 2019) can fit a Gaussian process (a model of noise which is correlated in time) together with the
transit, which Firefly cannot. Before anything of the kind is built, juliet is run on the injected transits whose truth is known. Nothing in the package changes.

## Scientific basis
- **Espinoza, Kossakowski & Brahm 2019 (1812.08549)**: the model (jitter, dilution and flux offset for each instrument, linear or Gaussian-process noise). Read: abstract, Section 1 and Section 2 up to Table 1. Its
  documentation was read by an agent: the worked examples fit a Gaussian process jointly with the transit, b and Rp/R\* directly, and limb darkening with uniform q1 and q2.
- **Foreman-Mackey et al. 2017 (1703.09710)**, celerite, whose approximate Matern kernel is used. **Not read**.
- No paper read shows that a Gaussian process gives honest errors of Rp/R\* for TESS. That is what is being tested.

## The runs
- **Data:** the injections 0 to 95 (ADR 0050, phase 0.3) and 96 to 191 (ADR 0086, phase 0.7), rebuilt from their `truth.json`, the same sector and the same injected transit. Firefly's fits of them, by 0.69.2, are those on record.
- **Priors:** Firefly's own for that run (its `Priors.csv`): P and t0 Gaussian, Rp/R\* uniform, a/R\* Gaussian. juliet's form for the rest: b uniform on 0 to 1, q1 and q2 uniform, no eccentricity, dilution 1.
- **Arm G (Gaussian process):** the whole sector, an approximate Matern kernel and a jitter, fitted with the transit. GP_sigma log-uniform from 1e-6 to 1, GP_rho from 1e-3 to 1e3 days (the documentation's ranges, the first cut to relative flux).
- **Arm W (without):** the points of Firefly's own windows (its `split_curve` files), each window divided by a quadratic fitted outside the transit before the fit, then the transit and a jitter. The baseline is thus held fixed.
- dynesty, 500 live points. Values are the posterior medians and errors half the 16th to 84th percentile range.

## Decisions
- **juliet is a reference for improving Firefly and TransitFit, not a second fitting engine** (the owner, 2026-12-31). Much of Firefly is built on what TransitFit does and writes, and a second engine would need each change to be tested twice. It is not made a dependency; a method which proves itself here is brought into Firefly or TransitFit.
- **The bundled TransitFit is kept as close to unmodified as possible** (the owner, 2026-12-31). A method is built on Firefly's side where it can be; a change to the TransitFit fork has to be the smallest which works, and its ADR says why Firefly could not do it.

## Acceptance test (written before the runs)
On the injections which both Firefly and juliet fitted with a transit (b not over 1 + Rp/R\*), each set by itself. The script is `validation/juliet/score.py`.
1. **Honest errors:** arm G has the true Rp/R\* within 1 error in 58 to 78% and within 2 in at least 90%, **in both sets**.
2. **It is the Gaussian process which does it:** the sum over the eight stars of the distance of the share within 1 error from 68% is smaller for G than for W, in both sets.
3. **Not bought with worse values:** the median of |fitted/true - 1| of Rp/R\* for G is no more than 1.2 times Firefly's, in both sets.

**What follows:**
- All met: a Gaussian process in Firefly is worth an ADR of its own (it needs a change to the bundled TransitFit). It is not built here.
- 1 met and 2 not: the honest errors are not from the Gaussian process, and what else differs is looked at next.
- 1 not met: a Gaussian process is not the remedy as juliet uses it, and it is struck from the list until there is a new reason.

**Reported without a criterion:** a/R\* and b; Firefly's and W's shares; times; the fits left out and why.

## Results (2026-12-31; `validation/juliet/result_2026-12-31.txt`)
192 injections in both arms, no tracebacks, none left out.

| Rp/R\* | first set: Firefly, W, G | second set: Firefly, W, G |
|---|---|---|
| Within 1 error (68%) | 49.0%, 68.8%, 82.3% | 56.2%, 79.2%, 86.5% |
| Within 2 (95%) | 79.2%, 92.7%, 97.9% | 88.5%, 95.8%, 100% |
| Median error | 0.67%, 1.66%, 2.83% | 0.67%, 1.52%, 2.53% |
| Median distance from the truth | 0.66%, 0.90%, 1.46% | 0.64%, 0.94%, 1.08% |
| Sum over stars of the distance from 68% | 1.80, 0.86, 1.86 | 1.22, 1.11, 1.50 |

1. **Not met:** G is within 1 error in 82.3% and 86.5%, over the 78% allowed: its errors are too large.
2. **Not met:** W is nearer to 68% than G, star by star, in both sets.
3. **Not met:** G's distance from the truth is 2.2 and 1.7 times Firefly's (1.2 allowed).

**So, as written:** a Gaussian process as juliet uses it is not the remedy, and it is struck from the list until there is a new reason.

**Seen, not tested:** W, without a Gaussian process and with the baseline held fixed, has errors near honest, but they are some 2.4 times Firefly's and its values about 40% further from the truth. It differs from Firefly in its limb darkening prior (uniform) and in using b, and which of these widens the errors is not known from these runs.

## What would make this wrong
- Arms G and W differ in two things from Firefly besides the noise: the limb darkening prior (uniform, against Firefly's model-based one) and b in place of inclination. Both can widen juliet's errors. A pass of G against Firefly alone therefore means little, which is why criterion 2 is against W.
- The injected limb darkening is the star's fitted one and the same law is fitted.
- Eight stars: a share can be out by 10 points, hence both sets.
