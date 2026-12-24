# 0073: Are Firefly's own radius ratios from TESS too small?

- Status: Accepted (2026-12-24: criterion 2, ours are not low; no code)
- Date: 2026-12-24

## Feature
ADR 0072 left a question open. Han et al. 2025 find published radius ratios that rest on TESS 6.1% too small, and known neighbours are not the cause. Firefly fits the same SPOC light curves. This ADR compares its Rp/R\* from TESS alone with values that cannot rest on TESS. No fit is made for it.

## Scientific basis
- Han et al. 2025 (arXiv:2506.19985), read for ADR 0072: fp = (p_TGLC - p_lit)/p_TGLC is 6.1% +- 0.3% for literature with TESS and -1.3% +- 1.4% without.
- **That a paper dated 2018 or earlier did not use TESS light curves is our rule**, from the first public TESS data being of December 2018. It was not checked paper by paper.
- The NASA Exoplanet Archive's `ps` table, one row for each paper. Its values are not re-read from the papers.

## Acceptance test (written before the work)
- **Ours:** the saved fits of TESS alone in the runs folder that show a transit (b under 1), with at least 100 live points, and that the verdict does not call `no valid solution`; one value a planet, the median of its runs. HAT-P-36 b's two fits and the twelve of the core-sharing test are included.
- **Published:** the median of the planet's `pl_ratror` in papers dated 2018 or earlier. Rows without a year (survey tables) are left out.
- f = ours / published - 1 for each planet; the median over planets, its error by bootstrap over planets.

1. **Ours are low, as in Han et al.,** if the median f is under -3% by 3 errors.
2. **Ours are not low in that way** if the median f is above -3% by 3 errors.
3. Anything else, or fewer than 12 planets, is undecided.
4. Any planet more than 5% off is named and its likely cause given if one is recorded; it is not left out.

**What was known beforehand:** HAT-P-36 b's Rp/R\* is about 2.5% above two such papers, KELT-11 b's about 10% below papers without TESS (`docs/literature-review-2026-12-21.md`), WASP-18 b's within 1%. The criteria were chosen with these in mind but without the table.

**What follows:** 1 means a search for the cause, by an ADR of its own. 2 means a sentence in the documentation. 3 means more planets, which the queue can fit.

## Result (2026-12-24, `validation/tessradii/result_2026-12-24.txt`)
220 different fits of TESS alone were read, one zip could not be; 21 planets have both a fit that passes and a paper dated 2018 or earlier.

- **Criterion 2 is met: ours are not low.** Median f -0.7 +- 0.6%, 3.8 errors above -3%; mean -0.3 +- 0.7%.
- **Criterion 4:** only KELT-11 b is more than 5% off, at -10.4%. Two TESS-only fits by others give what ours do (0.0464 and 0.0475), so the difference is between TESS and the older data and not in Firefly's fit; its cause is not known.
- 20 of 21 are within 4%, and 13 of 21 are below the papers, which chance gives easily.

**With ADR 0072:** the SPOC light curves, fitted by Firefly, give these planets the radii that were known before TESS. So neither the light of known neighbours nor the SPOC light curves in themselves make a radius 6% too small, for bright and well studied planets. What Han et al. see among TESS's own discoveries is not tested here.

## Decisions
**Nothing is built.** The limitations page says what was compared and for which planets.

## Expected behaviour
Nothing changes in a run.

## Verification
Published numbers, independent of TESS by their date.

## What would make this wrong
- The radius ratio depends a little on the band, and the older papers used many.
- The planets are the ones chosen for the scoreboard: bright, well studied and mostly large. Han et al.'s sample is mostly TESS's own discoveries, which have no papers without TESS. This test cannot speak for them.
- An older ground-based value can itself be off; a single paper's error is not used, only the median.
