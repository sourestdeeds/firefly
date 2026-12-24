# 0079: Radii that no atmosphere can explain

- Status: Proposed (written before the code, and before a value of the table that sets the limit was looked at)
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

## Expected behaviour
For a joint fit with such a filter, a warning that names both filters, the difference in percent and in scale heights. `atmosphere.json` holds the numbers for every filter.

## What would make this wrong
- The published spectra were cleaned by their authors, and some had an offset fitted between instruments: real broad bands may differ by more than the table shows.
- A planet with an escaping atmosphere is much larger in a few narrow lines; no broad band shows it.
- The archive's mass is wrong.
