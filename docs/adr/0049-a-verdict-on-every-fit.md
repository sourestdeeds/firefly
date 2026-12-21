# 0049: A verdict on every fit

- Status: **Proposed** (2026-12-21); acceptance test written before the code, after the exploration described below
- Date: 2026-12-21

## Feature
Every run ends with one of three grades and the reasons for it, on the screen and in `verdict.json` in the zip: **do not use** (the fit failed), **caution** (it finished, and something about it says that its values or errors may be off) or **no problem found**. Roadmap 0.1 and stage 3: someone who types only a planet's name should not have to know which of a dozen warnings matters. The checks that exist (wrong-level curves ADR 0034, fold alignment and batch agreement ADR 0010 and 0016, the inclination warning ADR 0026) become its inputs and keep their own lines.

## Scientific basis
**No published thresholds are claimed.** `docs/literature.md` was read first: it holds no paper that gives a pass or fail rule for a transit fit, and none was read for this ADR. Buchner 2023 (arXiv:2101.09675, read before; section 4.5.2) is the source for plateaus as a failure of nested sampling, which is the mechanism of our no-transit fits (ADR 0040). The thresholds below come from our own saved runs and are stated as such.

## What the saved runs show (exploration, 2026-12-21, before any rule)
`validation/verdict/features.py` reads 281 finished runs (19 planets; 183 different fits of the 14 planets that have a consensus of published values) and `explore.py` compares them with it.
- **Fits with no transit separate completely.** For the 22 with b above 1 + Rp/R\*, Rp/R\* over its own error is 1.8 to 4.7; for the 131 fits near the published values it is 36 or more. No point of the model is in transit and chi-squared per point is above 4,000.
- **A fit that is far off for another reason mostly looks healthy.**
  - *HD 3167 b* lands in a good mode (a/R\* 4.6 to 4.9) or a bad one (2.75, 2.80, 3.74). **chi-squared per point is 1.615 to 1.618 in all of them**, beta 0.79 in all, and so are the errors: nothing in one run tells which it is. What can be said in both is that the inclination is hardly measured (its error is 0.22 of the prior's width, against a median of 0.012 for the near fits).
  - *55 Cnc e* (a/R\* 2.6 to 3.0, published 3.52) has chi-squared per point 2.5, a sign that the errors are too small, though so do good HST fits (3 to 4) and good JWST fits (up to 10).
  - *KELT-11 b*'s Rp/R\* is 10% under the published median in every run that finds the transit, **with every signal healthy**.
  - *WASP-18 b* with the whole-orbit window (Rp/R\* 2% high, ADR 0037) has beta 8.4; with the capped window 1.4.
- So **a run can tell that it failed; it often cannot tell that it is biased.** The best grade is therefore called "no problem found" and never "trust" or "good", and the text beside it says what was not checked.

## Decisions (proposed)
| Decision | Why | Rejected |
|---|---|---|
| Three grades: `do not use`, `caution`, `no problem found` | See above: the third must not promise what a run cannot know | trust / caution / do not use (roadmap stage 3's words); a score out of 100 (a number invites trust in it) |
| **Do not use** if any of: b > 1 + Rp/R\*; Rp/R\* under 5 of its errors; any curve at the wrong level (ADR 0034); no result file or a non-finite value | Each is a fit that is not of a transit. 5 lies in the empty range 4.7 to 36, near its lower end | Distance from the archive's value: the archive is one solution, and a verdict that agrees with it by construction is circular |
| **Caution**, each with its sentence, if any of: chi-squared per point above 2; red noise beta above 2; the first-stage batches disagree (scatter above 8 times their errors); the inclination or a/R\* hardly measured (error above 0.15 and 0.6 of its prior's width); the posterior over 2 prior widths from the prior's centre; more than 5% of the detrending coefficients at 90% of their limit; a filter folded out of line (ADR 0010) | Read off the exploration, so in-sample: the table above is why each is there | Making any of these a failure: good fits have them too |
| Only what the run itself knows is used, never the published values | The user's planet may have none | |
| The archive's value stays in the results block, beside the verdict and not part of it | As now (ADR 0038) | |
| Nothing is rerun and no value changes | Stage 4 is a separate decision | |

## Acceptance test (written before the code)
All the saved runs were looked at to choose the rules, so scoring them again shows only that the code does what the table says.
1. **In-sample:** 22 of 22 no-transit fits get `do not use`; of the 131 near fits none does, and the share that get `caution` is reported (not a criterion; the unmodified thresholds decide it).
2. **Out of sample, the test that counts:** every run finished after this file was committed, beginning with what is left of the ADR 0047 queue (WASP-4 b twice, HD 3167 b twice). **Predictions:** WASP-4 b `no problem found` in both; HD 3167 b `caution`, for the inclination, in both, whichever mode it lands in.
3. **By injection** (ADR 0050, to be written): real curves with a transit of known shape put in. `do not use` must be given to at least 95% of the fits that find no transit and to at most 5% of those within 3 sigma of the truth. **And `caution` must mean something**: fits more than 3 sigma from the truth must get it, or worse, at least twice as often as those within; if not, the caution rules are dropped rather than kept as decoration.
4. The verdict never stops a run, adds under 5 s for 224 curves, and a check that cannot be made is named as not made.

## Expected behaviour
```
Verdict: caution. The inclination is hardly measured (its error is 0.22 of the prior's width), so a/R* and the inclination may be one of several solutions.
Not checked: whether another solution fits as well (one run cannot tell).
```

## What would make this wrong
- Users reading "no problem found" as "right". The second line is there for that, and the name.
- Thresholds fitted to 14 mostly bright, mostly hot-Jupiter planets fitted from TESS: criterion 3 is the check.
- HD 3167 b-like planets: a second run would tell more than any check of one. That is stage 4, not this.
