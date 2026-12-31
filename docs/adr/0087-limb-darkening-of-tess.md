# 0087: How far to trust the model limb darkening of a TESS fit

- Status: Accepted as an option (2026-12-31): criterion 1 not met, so TESS alone keeps a multiplier of 1. The test below was written before the code and the runs
- Date: 2026-12-30

## Feature
`ldtk_uncertainty_multiplier` for a fit with TESS alone, as an option: how many times wider than LDTk states the constraint on the limb darkening is. Fits with JWST or HST use 10. TESS alone uses 1 and ignores the argument with a message. The question is whether TESS should use 10 as well. This is test H of ADR 0031, planned on 2026-12-13 and never run.

## Scientific basis
- **Hayes et al., arXiv:2103.12139** (as `docs/literature.md` records it): 10 "for all five systems", TESS and ground included, from a comparison of model grids. No paper read calibrates the 10 against data.
- **Patel and Espinoza 2022, arXiv:2203.05661** (Table 2, Figs. 8 and 9, Section 4, read again on 2026-12-30): in the TESS band the mean of theory minus observed is -0.072 +- 0.018 for u1 and +0.107 +- 0.022 for u2, for PHOENIX models by the r-method, and -0.058 and +0.107 with the code of Espinoza and Jordan. TransitFit compares the coefficients with LDTk's PHOENIX profile, which is of this kind. If the coefficients are got from synthetic light curves instead (their SPAM), the offsets nearly vanish (-0.02, +0.04), so part of them is the way of fitting a quadratic law to a profile and not the star. TransitFit has that part.
- **Our notes had the sign and the size wrong** (observed minus theory, -0.1 and +0.2, which are the worst method's); corrected with this ADR.

**An estimate made before the test was written:** noiseless transits of the scoreboard's 14 planets with u1 larger by 0.065 and u2 smaller by 0.107 than the models, fitted with the constraint as it is and ten times as wide. Rp/R\* comes out 0.3% too small in the median either way; that is 0.55 of its error now and 0.26 with 10, the error being 1.6 times as large. For the best measured it is about 1 error now (WASP-18 b: 3.9, and 0.6 with 10).

## How
**The injections of ADR 0050 gave the planets the limb darkening of our own fits, which is that of the models, so they cannot show this.** New ones: the same eight stars, shapes and sectors by new numbers, and limb darkening off the models by `s x (+0.065, -0.107)`, with s uniform from 0 to 2 for each injection. The mean is the published one. **The spread is ours:** no star-to-star spread is given beyond the trend with temperature, and s = 0 lets some stars follow the models.
- **Two sets,** as ADR 0050's addendum asks: numbers 192 to 239 at phase 0.3, and 240 to 287 at phase 0.7.
- **Two arms on the same injections:** a multiplier of 1 and of 10. One frozen version, `nlive` 400, else the defaults. 192 fits.

## Acceptance test (written before the code and the runs)
By the medians. "No valid solution" is left out of 1 to 3, as in ADR 0050; comparisons between arms are over the injections valid in both.
1. **Honest errors:** with 10, over both sets, Rp/R\* within 1 error in 58 to 78% of the fits and within 2 in at least 90%.
2. **Better, twice:** in each set by itself the share within 1 error of Rp/R\* is nearer to 68% with 10 than with 1. A tie is not better.
3. **The rest holds:** with 10, over both sets, a/R\* and b within 1 error in 58 to 78% and within 2 in at least 90%; and the median distance from the truth of Rp/R\* and of a/R\* is no more than 5% larger than with 1.
4. **No new failures:** with 10 no more fits are `no valid solution` or over 3 errors off in any of the three than with 1.
5. **Not needlessly wide:** the median error of Rp/R\* is no more than twice that with 1.
6. With the option left alone everything is as before (dry run), and mutations are caught.

**What follows.** All met: a scoreboard of the 14 planets with 10; it becomes the default if every planet has a transit, the median distances of Rp/R\*, a/R\* and i are no more than 5% larger than on 2026-12-25 (1.15%, 2.05%, 0.47%), and no planet gets worse by over 1 sigma. If 1 or 2 fails it stays an option and TESS keeps 1. If only 3, 4 or 5 fails the owner decides. **No value between 1 and 10 is tried on these injections;** that would need others.

**Reported without a criterion:** both arms by s below and above 1, by star, and the fitted coefficients against the true ones.

## Results (2026-12-31; `validation/injection/ld_2026-12-31.txt`, `ld_score.py`)
192 fits, no tracebacks; all 96 injections are valid in both arms.

| 96 injections | multiplier 1 | 10 |
|---|---|---|
| Rp/R\* within 1, 2 errors (68%, 95%) | 51.0%, 70.8% | 57.3%, 85.4% |
| a/R\* | 64.6%, 86.5% | 59.4%, 90.6% |
| b | 67.7%, 89.6% | 60.4%, 91.7% |
| Median distance of Rp/R\*, a/R\* | 0.865%, 1.908% | 0.770%, 2.030% |
| Median error of Rp/R\* | 0.736% | 0.897% |
| No valid solution or over 3 errors off | 15 | 8 |

1. **Not met:** 57.3% within 1 error (58% needed; 55 fits of 96, one short) and 85.4% within 2 (90% needed; 82 fits, five short).
2. **Met:** nearer 68% in each set (54.2 to 56.2%, and 47.9 to 58.3%).
3. **Not met:** the median distance of a/R\* is 6.4% larger (5% allowed). a/R\* and b are within their ranges, and Rp/R\* is 11% nearer the truth.
4. **Met.** 5. **Met** (1.27 times). 6. **Met** (#248).

**So, as written:** it stays an option and TESS alone keeps 1. No value between 1 and 10 is tried on these injections. The fitted coefficients hardly move towards the true ones (u1 -0.035 to -0.037, u2 +0.091 to +0.082).

## What would make this wrong
- The offset is of a quadratic law fitted to data that follow a quadratic law. A real star follows none exactly.
- The eight stars are from 4,400 to 5,850 K; the offsets of cooler and hotter stars are larger.
