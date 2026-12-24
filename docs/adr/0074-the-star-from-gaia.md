# 0074: Is a/R\* from a uniform catalogue of stars closer to the published values?

- Status: Accepted (2026-12-24: no criterion met; nothing built)
- Date: 2026-12-24

## Feature
Roadmap item 0h, first part. The prior on a/R\* and the star check of ADR 0071 use the host's mass and radius as the archives hold them, from hundreds of papers of uneven quality. Would one uniform set based on Gaia do better? This ADR compares them with published a/R\*. It makes no fit and changes nothing by itself.

## Scientific basis
- **ADR 0027:** host values from the archive's other papers were no closer to published a/R\* than the archive's own (6.4% against 5.6%, one value a planet). It did not try a uniform catalogue.
- **TIC v8, Stassun et al. 2019 (arXiv:1905.10694)**, Section 2.3 read in the raw text on 2026-12-24. Radii from Gaia DR2 parallaxes and bolometric corrections. Masses from one relation with the effective temperature (Table 3; at 5940 K 1.085, limits 0.965 and 1.22), which "should be regarded with caution" for subgiants. M dwarfs come from the Cool Dwarf list.
- **Gaia DR3 FLAME, Fouesneau et al. 2023 (arXiv:2206.05992)**, the parts on FLAME read in the raw text on 2026-12-24. Radii of giants agree with asteroseismic ones "at the 1% level with a scatter of 4%"; masses of main-sequence stars agree with Casagrande et al. 2011 with a scatter of 0.042 solar masses. Solar metallicity is assumed; caution is advised below [M/H] of -0.5. Creevey et al. 2023 (arXiv:2206.05864), the overview: only its passages on FLAME were read.
- **Arithmetic, ours:** a/R\* goes as M^(1/3)/R, so 12% in the mass is 4% and 4% in the radius is 4%: about 6% together. The archive's 5.6% is no worse, so little is to be expected.
- **No paper was found** that recommends either catalogue for a prior on a/R\*.

## Acceptance test (written before the work)
The targets are those of ADR 0027: a/R\* of papers other than the archive's default one, without the circular ones, one median a planet, from the same table of 2026-12-13. For each catalogue, on the planets that it has both a mass and a radius for:
- A is the default row's a/R\*, T the TIC's, F FLAME's, by Kepler's third law with the default row's period. TA and FA are the geometric means with A. Default rows that take their star from TIC v8 are left out for T.
- The distance is |predictor / target - 1|.

1. **A catalogue is a better centre** if the median distance of T or F is under A's by more than 1 percentage point and by 3 errors (bootstrap over planets, paired).
2. **It is worth adding to A** if TA's or FA's is, by the same measure.
3. **It is worth a place in the star check** (one more row beside the archives') if, of the planets whose A is more than 20% off, the catalogue is within 10% for at least a third, and the catalogue is itself more than 20% off for under 10% of all planets.
4. Fewer than 200 planets in a comparison is undecided.

**What follows:** 1 or 2, a trial in fits with an acceptance test of its own, judged by Rp/R\* and b and not by a/R\* (ADR 0051). 3 alone, a row in the check. None, nothing is built and the roadmap item is closed.

## Result (2026-12-24, `validation/stars/result_2026-12-24.txt`)
Both catalogues by the hosts' TIC and Gaia DR3 numbers; ESA's server answered 503 at first and was asked again.

| | Planets | Archive's a/R\*, median distance | Catalogue's | Mean of the two | Over 20% off: archive, catalogue |
|---|---|---|---|---|---|
| TIC v8 | 940 | 5.4% | 7.7% | 6.0% | 17.1%, 17.8% |
| Gaia DR3 FLAME | 655 | 5.6% | 7.8% | 6.2% | 18.0%, 19.2% |

- **Criterion 1 not met:** the catalogues are further off, by 2.3 +- 0.3 and 2.1 +- 0.4 points, about what their errors lead one to expect. Both give a/R\* a little low (3 and 5%).
- **Criterion 2 not met:** averaging with the archive's value makes it slightly worse.
- **Criterion 3 not met:** where the archive is over 20% off, the catalogue is within 10% for 9% (TIC) and 1% (FLAME) of the planets, not a third.
- Criterion 4: enough planets.

**Seen on the way:** where the archive's value and the published a/R\* are over 20% apart, the uniform catalogues almost never side with the published one. So it is likely that many of those published a/R\* are the ones that are off, which is what the star check of ADR 0071 looks for in our own fits. That is an inference; no such paper was looked at.

## Decisions
**Nothing is built.** The priors and the star check keep the archives' masses and radii. With ADR 0027 this has now been asked of other papers' values and of two uniform catalogues, with the same answer.

## Expected behaviour
Nothing changes in a run.

## Verification
Published numbers and public catalogues.

## What would make this wrong
- Many published a/R\* were fitted with a prior from the star, which favours the literature's stellar values (A) over a catalogue's.
- A star with a companion is too bright, and so too large, in both catalogues.
