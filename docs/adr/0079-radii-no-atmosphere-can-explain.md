# 0079: Radii that no atmosphere can explain

- Status: Proposed, **its test is not met and by its own rule it is not built** (2026-12-24). Whether a narrower form is built is the owner's decision
- Date: 2026-12-24

## Feature
In a fit of several filters Rp/R\* is free in each. An atmosphere makes it differ by a few scale heights and no more. A filter that differs by more is a bad curve, or the shared geometry is wrong, and nothing says so today. This adds a check after the fit that names such a filter, and a sentence to the warning on the timing of a filter that says how far an uneven atmosphere could move it. **It changes no result.** The research and a first look at our own fits are in `docs/atmosphere-research.md`.

## Scientific basis
Read as `docs/literature.md` says:
- **Alexoudi et al. 2020 (arXiv:2007.07716)**, Eq. 2: H = k T / (mu g). And a wrong impact parameter shifts Rp/R\* by a scale height and more, most in the blue.
- **Stevenson 2016 (arXiv:1601.03492)** and **Brande et al. 2023 (arXiv:2310.07714)**: features of 1.8 +- 0.3 H in the middle, and attenuation up to 6 H.
- **Yip et al. 2020 (arXiv:2009.10438)**: instruments can disagree by more than an atmosphere does.
- **Murphy et al. 2024 (arXiv:2407.17564)**: limbs that differ move the mid-time, by half the change of the two contact times (Eq. 11).
- **No paper that was read gives a limit for broad bands.** It is taken from the published spectra themselves, NASA's table `transitspec`.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Each filter against the best measured one of the fit | One reference, which the warning names, since it may itself be the bad one | The mean of all, which a precise bad filter pulls |
| Three conditions: more than N scale heights, more than 3 errors, and more than 3% of the radius | The first is the point. The second is for weak filters. The third is for heavy planets, whose H is so small that instruments never agree to a few of them; it is our number, from the 2 to 4% by which our radii differ from older papers (ADR 0073) | Scale heights alone |
| H with mu = 2.3, the archive's mass less its error, and the equilibrium temperature without reflection | Each makes H larger, and so the check slower to speak | Best values |
| Nothing is said without a measured mass; one from a mass-radius relation does not count | H would rest on the radius that is being checked | |
| A warning; the verdict does not use it yet | One release of use first, as with the other checks | |

## Acceptance test (written before the work)
**The limit.** `transitspec` from 0.4 to 5 micrometres; for each planet and paper the points are averaged into broad bands (edges 0.4, 0.55, 0.7, 0.85, 1.1, 1.7, 3, 4 and 5), and each band is set against the best measured one of the same paper with the three conditions above. The planets are sorted by name and dealt out in turn into two halves. **N is the smallest whole number for which at most 2% of the bands of the first half are named.** If that is over 12, the check is not specific and is not built.
1. In the second half at most 5% of the bands are named.
2. Of the filters of our saved joint fits whose a/R\* is within 5% of the published value, at most 5% are named (the same planet and filter counted once for each value).
3. Found: WASP-39 b's PRISM curve in each fit that has it, and at least one filter in each saved fit of HAT-P-26 b whose a/R\* is more than 20% off.
4. Found: the two pairs of radii of HAT-P-36 b in Janiak et al. 2026 (Johnson R and Sloan r; TESS and Sloan i).
5. The sentence on timing gives 20 s for five scale heights of WASP-39 b within 10%, as Murphy et al. do.
6. Without a mass or a temperature nothing is said; a failure is one line and never stops a run; mutations are caught.

## Result (2026-12-24): not met
`validation/atmosphere/published.py`, `our_fits.py` and the numbers in `result_2026-12-24.txt`; the draft of the calculation is `firefly/analysis/atmosphere.py`, which nothing calls.

| Criterion | Result | |
|---|---|---|
| The limit | At 9 to 15 scale heights 4 of the 185 bands of the first half are named, 2.2%, and at most 2% was asked. No N up to 12 passes | **not met** |
| 1. Second half | No N to test it with; 3.9% at 12, 5.2% at 8 to 10 | not decided |
| 2. Our good fits | No N; 0 of 82 filters at 5 to 12, 1 at 4, 6 (7%) at 3 | not decided |
| 3. PRISM, and HAT-P-26 b's wrong fits | PRISM in 4 of 4 fits up to 8, in none from 10. Of the 5 wrong fits, 4 are found at 3, 2 at 4, 1 at 5 to 10 and none at 12 | **not met at any N** |
| 4. HAT-P-36 b | Both pairs, 27 and 32 scale heights | met |
| 5. Timing | 23.3 s for 20 s, 17% off. Our formula divides by the slope of the path at the limb, (1 - b^2)^0.5, without which it gives 19.7; which of the two the paper uses was not checked | **not met** |
| 6. Silence and failure | Not wired in, so not tested | open |

**The test of the limit had a flaw.** It averaged whatever points a paper has into broad bands, and so counted single spectral lines, where an escaping atmosphere is much larger, as broad bands: two of the named bands are KELT-9 b's. The criterion stays failed.

**A second look, made after the data were seen, so it is no test.** With bands of which the points cover at least a tenth, 52 planets and 209 compared bands are left. At 5 to 15 scale heights none of the 124 of the first half and 2 of the 85 of the second (2.4%) are named. At 5 to 8 none of our 82 good filters is named, and all four PRISM curves and both HAT-P-36 b pairs are.

**What it would be good for.** It finds a bad curve in a fit that is otherwise right. It does not find a wrong geometry: that moves all the radii together, and moves them apart by less than the limit in four fits of five. The PRISM curve is a case that was known before, so it shows that the check speaks, not that it finds new faults.

## Expected behaviour
For a joint fit with such a filter, a warning that names both filters, the difference in percent and in scale heights. `atmosphere.json` holds the numbers for every filter.

## What would make this wrong
- The published spectra were cleaned by their authors, and some had an offset fitted between instruments: real broad bands may differ by more than the table shows.
- A planet with an escaping atmosphere is much larger in a few narrow lines; no broad band shows it.
- The archive's mass is wrong.
