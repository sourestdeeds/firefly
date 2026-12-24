# 0081: Noise that is correlated in time, as part of the fit

- Status: **Not shipped** (2026-12-24): criterion 3, the one that counts, was met by the first 60 trials and not by the 60 fresh ones. The code is complete on the branch `feat/correlated-noise`
- Date: 2026-12-24

## Feature
TransitFit takes the points of a curve as independent. The noise of JWST's curves is not: 20 minute means scatter 1.4 to 4 times more than independent points would allow (`docs/radio-astronomy-research.md`), so the errors of a fit are too small. `firefly(correlated_noise=True)` gives each JWST and CHEOPS curve a slow noise term, whose strength is measured from the curve before the fit, and integrates it out in the likelihood. **An option, off by default.**

## Scientific basis
Read as `docs/literature.md` says:
- **van Haasteren and Levin 2013 (arXiv:1202.5932)**: parameters that enter linearly can be integrated out in closed form in the presence of correlated noise, and leaving such noise out can bias the others severely.
- **van Haasteren and Vallisneri 2014 (arXiv:1407.1838)**: such noise as a sum of sines and cosines with Gaussian weights, which gives a covariance of low rank that is cheap to invert.
- **Arzoumanian et al. 2015 (arXiv:1505.07540)**: a power law for its spectrum, beside a white term, as the standard of pulsar timing.
- **Cubillos et al. 2017 (arXiv:1610.01336)**: the usual remedies in exoplanet work covered the truth in some 45 to 65% of the trials where 68% was right. So the test below is one of coverage.

No paper read applies the pulsar timers' form to a transit fit; the search of 2026-12-24 found none.

## The model
For a curve of length T: sines and cosines of the frequencies j/T, j = 1 to m, up to one cycle in 20 minutes and at most 30. Each has a weight with mean 0 and variance `A^2 j^-g`. With V the variances of the points as TransitFit has them (its jitter term included), F the sines and cosines and Phi their variances, the covariance is V + F Phi F^T, and

`-2 ln L = r^T V^-1 r - d^T S^-1 d + ln|V| + ln|Phi| + ln|S| + n ln 2 pi`, with `d = F^T V^-1 r` and `S = Phi^-1 + F^T V^-1 F`.

**A and g are found before the fit and then held**: the values that make the curve most likely once the level, the baseline and the first-order changes of the transit (radius, a/R\*, impact parameter, time and limb darkening) are integrated out with flat priors, so that noise which the fit of the transit has taken up is allowed for. Sampling them would need new parameters in TransitFit.

## Acceptance test (written before the code)
1. **The mathematics.** The low-rank form agrees with the dense covariance to 1e-8 in ln L; with no slow noise the likelihood is TransitFit's own to 1e-9, with and without its jitter term.
2. **Coverage, simulated noise.** 60 curves with the times and white noise of real JWST curves (all planets but WASP-39 b), a random transit, and noise of this model with random A and g in the range measured. The 68% interval of Rp/R\* and of the mid-time each hold the truth in 56 to 80% of them (two standard deviations of 60 trials).
3. **Coverage, real noise.** The same with the residuals of real curves in place of simulated noise, shifted round by a random time and turned over at random, on a transit of known shape: 56 to 80% again. **This is the test that counts**, since the noise need not follow our model.
4. **No harm on white noise:** the errors of Rp/R\* grow by at most 10% in the median, and the coverage is within the same range.
5. In 2 and 3 the coverage of the present way (independent points, their scatter fitted) is reported beside it. **If that is within 56 to 80% in 3 already, the feature is not needed and is not shipped.**
6. **In Firefly:** WASP-39 b with NIRISS and with TESS and NIRISS, off and on: a/R\* and i move by under 1 combined error; the change of the errors and of the 40 s between the two missions is reported. The time is at most 3 times as long.
7. Off, nothing changes (dry run and the end of a run); a curve for which it fails is fitted as before, with a line; mutations are caught.

**If 3 is not met the option is not shipped**, and what was found is recorded.

**Added while it was built, before the runs of 6:** TransitFit's folded stage holds the level and the baseline of the first stage fixed. On a small fit that made the final error of Rp/R\* 0.4 of the first stage's, which the coverage trials cannot see, since they integrate the baseline out. So in that stage the noise term includes a level and a quadratic baseline that are free. **Asked of the fits of 6 as well:** the final errors of Rp/R\* are at least 0.7 of the first stage's.

## First result (2026-12-24)
`validation/noise/first_rule_2026-12-24.txt`, 60 trials each, the share of the 68% intervals that hold the truth:

| | Rp/R\*, independent points | Rp/R\*, correlated | Mid-time, independent | Mid-time, correlated |
|---|---|---|---|---|
| Real noise (3) | 53% | **62%** | 42% | **63%** |
| Simulated noise (2) | 43% | **53%** | 30% | **52%** |

**3 is met, 2 is not** (56 to 80% was asked). The slow noise was only taken into the fit where it made the curve likelier by 5 in ln L, and 24 of the 60 simulated curves, all of which had some, fell short of that: they held the truth in 50 and 42%, those where it was found in 56 and 58%. Asking for strong evidence is the wrong way round here, since leaving out noise that is there does the harm.

**Changed once, before the next trials: 0.5 in ln L is enough.** 2, 3 and 4 are then run on 60 trials each with other curves and other random numbers, and read as they were written. The present form of 3 has to be met again.

## Second result (2026-12-24)
`validation/noise/second_rule_2026-12-24.txt`, 60 fresh trials of each kind, the share of the 68% intervals that hold the truth:

| | Rp/R\*, independent points | Rp/R\*, correlated | Mid-time, independent | Mid-time, correlated |
|---|---|---|---|---|
| **Real noise (3)** | 42% | **50%** | 40% | **63%** |
| Simulated noise (2) | 45% | 67% | 33% | 68% |
| White noise (4) | 70% | 70% | 57% | 57% |

- **2 and 4 are met.** On white noise the errors grow by nothing in the median.
- **3 is not met:** 50% for Rp/R\*, where at least 56% was asked. The mid-time is met again. Both sets of real trials together give 56% for Rp/R\* and 63% for the mid-time, against 48 and 41% with independent points, but the first set was fitted with the earlier rule and had already been read.
- **By the rule above it is not shipped,** and 6 was not run.

**What it says:** on noise that follows the model the method is right (2). Real noise does not follow it well enough: single jumps, noise that is stronger in one part of the visit, and residuals from which a fitted transit and baseline had been taken out are not of one power law over the whole curve. **The errors of today are worse in every row of real noise,** and the mid-times gain most: held in 41% of the trials, and in 63% with the noise term.

**What could be tried,** each with its own test: a term for the mid-times alone, where it was met twice; noise whose strength may change along the curve; the amplitude sampled and not held.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| In TransitFit's likelihood, replaced while it runs, as ADR 0028 does for long exposures | No change to TransitFit | A correction of the errors after the fit: it cannot mend the values, and Cubillos et al. found such corrections too small |
| Strength held, not sampled | TransitFit's parameters are a fixed list | |
| JWST and CHEOPS only | TESS's noise is close to white (0.9 to 1.24) | |
| In a folded fit only for filters of one curve | Folding lays the noise of several visits over each other | |

## What would make this wrong
- A transit is itself a slow signal: where the noise is strong and the curve short, the noise term can take up part of it and the errors grow beyond use.
- Jumps (ADR 0077) and bad points (ADR 0080) are no slow noise, and would be taken for it.
