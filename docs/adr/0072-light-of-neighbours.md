# 0072: Does the light of neighbouring stars make our radius ratios too small?

- Status: Accepted (2026-12-24: outcome 2, known neighbours are not the main cause; no code)
- Date: 2026-12-23

## Feature
A TESS pixel is wide, so the light of other stars falls into the aperture, makes a transit shallower and Rp/R\* smaller. Nothing in the light curve shows it. The SPOC pipeline subtracts an estimate of that light from the flux Firefly fits, and writes the target's share of the light in the aperture into every file (`CROWDSAP`). This ADR asks whether the estimate is good enough, and only then what to build: nothing, a warning, or a correction. Roadmap item 0h, third part.

## Scientific basis
- **Han et al. 2025, "Hundreds of TESS exoplanets might be larger than we thought" (arXiv:2506.19985)**, Sections 1 to 5 and Appendix A read in the raw text on 2026-12-23. Their fractional difference is fp = (p_TGLC - p_lit)/p_TGLC (Eq. 1). Weighted median fp: 6.1% +- 0.3% for 228 planets whose published p uses TESS (Eq. 3), -1.3% +- 1.4% for 29 whose p does not (Eq. 2), 1.47% +- 1.43% for 30 Kepler planets (Eq. 4). They "suspect that undercorrected contamination in the literature photometry may be the cause" and say that the SPOC model "often fails to account for the irregularities of the shape of the TESS PSF".
- **What the paper does not show.** It does not compare fp with the amount of light from neighbours. It splits the fits by magnitude, period and cadence and finds the halves "statistically indistinguishable". Neighbours should matter less for a bright star, so this is not what blending predicts. Its published values come from several pipelines, not SPOC alone (Appendix A).
- **Arithmetic, ours.** The depth goes as p^2, so p too small by 6.1% needs about 12% of the light to be left in. If the share of others is 1 - C and a fraction k of it is left in, fp is about k (1 - C) / (2 C). A star with C = 0.99 cannot have fp above 0.5% from the light SPOC knows of, whatever k is.
- **Not read:** the papers on the SPOC crowding correction itself, Lund et al. 2021 and Parviainen et al. 2021, which Han et al. cite for its errors.

## Acceptance test (written before the work)
Write x = (1 - C)/C, with C the median `CROWDSAP` over a planet's two-minute SPOC files.

**A. The published sample.** fp of Han et al.'s TESS-dependent planets (one value a planet, the weighted mean of its sectors) against x, a line fp = a + s x fitted with weights and an extra scatter, errors by bootstrap over planets.
1. **Blending is the cause** if s is above 0 by 3 errors and the median fp of the planets with C above 0.98 is under 2%.
2. **Blending is not the main cause** if the median fp of the planets with C above 0.98 is above 3% by 3 errors, whatever s is.
3. Anything else is undecided, and is reported so.
4. A sample of at least 100 planets with a `CROWDSAP`, at least 30 of them with C above 0.98; fewer is undecided.

**B. Our own fits.** Rp/R\* of Firefly's TESS-only fits against published values that do not use TESS, the planets of the scoreboard and any other fit at hand, the same line against x. The published values are chosen, and the list committed, before x is looked up.
5. **Something is to be corrected** only if s is above 0 by 3 errors here as well. A dozen planets may not be able to show it; the smallest s that could have been seen is stated.

**What follows:** 1 and 5 met, a correction gets its own test on fits. 1 met alone, at most a warning for crowded stars. 2 met, no code, and the documentation says that the paper's offset is not explained by neighbours. Undecided, no code.

## Results of part A (2026-12-24, `validation/neighbours/published_2026-12-24.txt`)
`CROWDSAP` of 2,196 two-minute SPOC files for 227 planets, all sectors to date; the script was committed before the last of them was read.

| Planets | Number | Median fp |
|---|---|---|
| C above 0.98 | 111 | 6.2 +- 0.5% |
| C from 0.9 to 0.98 | 67 | 5.0 +- 0.7% |
| C under 0.9 | 49 | 5.2 +- 1.0% |

- **Criterion 2 is met: blending is not the main cause.** The offset is there in full where under 2% of the light is from neighbours, which can change Rp/R\* by 1% at most.
- Criterion 1 is not met: s is -0.01 +- 0.02. Light left in untouched (k = 1) would give 0.5. Criterion 4 is met.
- Beside the criteria: the 137 planets whose published values used SPOC alone give s = -0.07 +- 0.03, so if anything the offset falls with crowding.
- **What the offset is, this does not say.** It can lie in the TGLC light curves or their fits, in the published values, or in companions too close for any catalogue. Han et al.'s Kepler and TESS-free samples argue against the first, with 30 and 29 planets.
- **Part B was not run.** With outcome 2 it could not have led to code. Whether Firefly's own Rp/R\* from TESS is low against values that do not use TESS is a question of its own, and open.

## Decisions
- **Nothing is built:** no correction and no warning for crowded stars (outcome 2).
- The test comes first, since each part needs no fit and the third may show that there is nothing to build.
- `CROWDSAP` rather than our own sum over Gaia stars: it is what the flux was corrected with. Gaia would be needed only for a correction, or for companions that SPOC's catalogue lacks.

## Expected behaviour
Nothing changes in a run until the test is read.

## Verification
Part A uses independent data (the paper's table and the headers of the TESS files). Part B uses our own fits against published numbers.

## What would make this wrong
- A companion too close for the catalogue SPOC uses is in no `CROWDSAP`. Ziegler et al. 2020, as quoted by Han et al. (not read here), found close companions for 117 of 542 hosts. Such light gives an offset with no slope, and could be behind outcome 2: outcome 2 says that the *known* neighbours are not the cause.
- fp also holds whatever TGLC itself gets wrong.
- The published values used many apertures and pipelines, which blurs s towards 0.
