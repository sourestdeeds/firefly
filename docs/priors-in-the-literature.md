# How published transit fits choose their priors

First pass, 2026-12-15 (roadmap, "Next, in order", item 2). Every paper in it also has a row in `docs/literature.md`, which is where what was read is kept; this file keeps the comparison across papers. It is evidence for the stage 2 rule ADRs; it decides
nothing. Every entry says where it was read. "Read" means the passage was read in the paper's own text (HTML where
arXiv has it, otherwise the PDF text extracted with `pypdf`), not through a summarising tool. Numbers are quoted as
printed; where a PDF table did not survive text extraction the entry says so.

## The sample, and the rule that chose it (written before reading)

1. The TransitFit paper and the three SPEARNET papers that used TransitFit (the roadmap's first choice).
2. Every other paper this repository already cites for a fit or a reference value of a benchmark planet (WASP-39 b,
   WASP-43 b, HAT-P-26 b): the five JWST WASP-39 b papers, the WASP-43 b discovery and follow-up papers, the WASP-39 b
   and HAT-P-26 b discovery papers, and Kreidberg et al. 2014.

Not a random sample, and not the population: eleven papers about three planets, plus the four SPEARNET papers. A rule
drawn from this table would be a rule from the tuning set (roadmap, "Rules that keep it honest"). The next pass should
add papers chosen by an independent rule (below).

All fifteen IDs were checked on 2026-12-15 (fourteen against the arXiv API, Hayes et al. against its arXiv abstract page); titles and first authors matched.

| Paper | arXiv | Read | Not read or not extractable |
|---|---|---|---|
| Hayes et al., TransitFit | 2103.12139 | the prior and limb-darkening passages, the case-study descriptions, Appendix A (HTML) | the full text; the numerical tables of priors, if any |
| A-thano et al., WASP-43 b | 2604.05907 | the TransitFit set-up, Table 4 (priors), the ephemeris fit paragraph (HTML) | the TauREx retrieval (Table 7), the rest |
| A-thano et al., HAT-P-26 b | 2303.03610 | the TransitFit set-up, Table 5 (priors) (HTML) | the rest |
| A-thano et al., WASP-11 b | 2604.05570 | Table 3 (priors) (HTML) | the TransitFit set-up text, limb darkening, the rest |
| Feinstein et al., NIRISS | 2211.10493 | every passage that mentions priors (PDF text) | the figures and Extended Data tables not in the text |
| Rustamkulov et al., PRISM | 2211.10487 | every passage that mentions priors (PDF text) | the fitting set-up of the other pipelines |
| Ahrer et al., NIRCam | 2211.10489 | the limb-darkening passage and the table captions (PDF text) | **Extended Data Tables 1 and 2, which hold the priors: their cells are not in the extracted text** |
| Alderson et al., G395H | 2211.10488 | every passage that mentions priors, nine pipelines (PDF text) | the tables |
| Carter et al., benchmark spectrum | 2407.13893 | the white-light joint fit in full (PDF text) | the spectroscopic fits |
| Gillon et al., WASP-43 b | 1201.2789 | the method passages and the limb-darkening table (HTML) | the rest |
| Faedi et al., WASP-39 b | 1102.1375 | the one passage that mentions priors (HTML) | the rest |
| Hartman et al., HAT-P-26 b | 1010.1008 | the one passage that mentions priors (HTML) | the MCMC set-up, if stated |
| Kreidberg et al., WASP-43 b | 1410.2255 | the spectroscopic fit set-up (HTML) | the retrieval |
| Hellier et al., WASP-43 b | 1104.2823 | searched for priors: none stated | most of the text |
| Esposito et al., GAPS XIII | 1702.03136 | searched for priors: none stated (the word occurs only as "priority") | most of the text |

## Second pass: papers chosen by an independent rule (rule written 2026-12-19, before the search was run)

The rule, fixed before any result was seen: **the first eight results, in order of submission, of the arXiv API query
`cat:astro-ph.EP AND all:"TESS" AND all:"transit" AND all:"limb darkening" AND all:"prior"` submitted from 2025-01-01 to 2025-03-31
(`sortBy=submittedDate`, `sortOrder=ascending`), keeping a paper only if it fits transit light curves itself (not a review, a
catalogue, a radial-velocity or a population paper); a paper dropped is listed with the reason, and the next result is taken in its place.**
It does not look at any planet of the benchmark set, and the window is a quarter chosen because it is the latest full one before this work.
For each paper read: the passage that says what the priors are (form, centre, width, and where the width comes from). "Read" is as above.

**Amendment, made before any title was read.** The query above returned 0 results when run (the API's `all:` field searches the title and abstract, not the text, and "limb darkening" with "prior" is rarely there; 7 results in all time). It was relaxed to `cat:astro-ph.EP AND all:TESS AND all:transit`, same window and order, which returned 35, and I looked at the count only before fixing the rule. The 35 titles were then listed and the first eight that fit transit light curves themselves were taken (judged from the title and abstract: dropped were a white-dwarf debris paper, a binary-synchronisation paper, a flare paper, a disintegrating-planet paper whose model is a dust tail, a population study, two radial-velocity-led papers, a Trojan paper, 2501.17272 (an atmosphere paper), 2501.14355 (a mass survey) and 2502.09267 (eclipsing binaries)).

| Paper | arXiv | Read |
|---|---|---|
| Baliwal et al., TOI-6038 A b | 2501.02272 | every passage that mentions priors (PDF text); the global fit is EXOFASTv2 |
| Thomas et al., TOI-5108 b and TOI-5786 b | 2501.03803 | the fit set-up passages and the notes of the parameter table (PDF text) |
| Vowell et al., 11 new brown dwarfs and very low mass stars | 2501.09795 | every passage that mentions priors (PDF text); EXOFASTv2 |
| Vach et al., a 16 Myr super-Neptune | 2502.00576 | the limb-darkening and free-parameter passages (PDF text) |
| Balsalobre-Ruza et al., KOBE-1 | 2502.01249 | the prior passages of the radial-velocity and transit fits (PDF text) |
| Rodrigues et al., TOI-512 | 2502.14472 | the prior passage and its table's caption (PDF text; the table itself not read) |
| Lee et al., TOI-6324 b | 2502.16087 | the transit-model passage (PDF text) |
| Barkaoui et al., TOI-6508 b | 2502.19940 | the prior and transit-parameter passages (PDF text) |

What they did (only what the passages say):
- **The stellar density, or the stellar mass and radius, is constrained by a Gaussian prior or by the stellar model in five of the eight (TOI-5108 and TOI-5786, TOI-6324 b, TOI-6508 b and the two EXOFASTv2 papers), the stellar radius alone in two more (TOI-512, KOBE-1), and none of the eight puts a width of a fixed fraction on a/R\*.** TOI-5108 and TOI-5786: "Gaussian priors on both the stellar density and the limb-darkening parameters for the TESS lightcurves. The mean of the density prior is calculated from the stellar masses and radii ... with the derived error as the variance"; TOI-6324 b: "Gaussian stellar radius and density priors derived in this work"; TOI-6508 b: Gaussian priors on the limb-darkening coefficients, the stellar mass, radius and temperature, with the stellar density a free transit parameter; TOI-512: a prior on the stellar radius from the stellar analysis; the two EXOFASTv2 papers fit the stellar models together with the transit, so a/R\* follows from the stellar mass and radius rather than from a prior of its own; KOBE-1: a Gaussian prior on the stellar radius. The width of the density prior is the error of the stellar parameters, not a fraction of a/R\*.
- **Inclination or impact parameter:** a uniform prior on the inclination "allowing for large values not inducing transits" (KOBE-1, for a search for a transit); the impact parameter as the free parameter and the inclination derived from it (TOI-6324 b, TOI-6508 b); the inclination a free parameter with the eccentricity parameters (Vach et al.). None gives a Gaussian prior on the inclination from an archive value.
- **Eccentricity:** fixed at 0 for an ultra-short period "due to tidal circularization" (TOI-6324 b); a circular and an eccentric fit made and the circular values adopted (TOI-5108, TOI-5786); both fitted and compared by BIC and AIC (TOI-6038 A b, EXOFASTv2); models with and without circular orbits compared for the radial velocities (KOBE-1); free `sqrt(e) cos w` and `sqrt(e) sin w` (Vach et al.); TOI-6508 b assumed a circular orbit for one radial-velocity set and an eccentric one for the other. Two of the eight fix it or adopt the circular fit; the rest fit or compare it, mostly because they have radial velocities.
- **Limb darkening:** Gaussian priors from tabulated values (Claret 2017 in Vach et al.), or fixed to LDTk values (TOI-512, with Kipping's q1, q2 parametrisation), or fitted with Kipping's parametrisation (TOI-6324 b).
- **Period and mid-time:** Gaussian or tight uniform priors from a transit-search result or the SPOC report, centred on the data, not on an archive.

**What it adds to the observations below.** The two schools of the first pass (narrow priors at the discovery paper's values, or wide on purpose) are not the only choice: five of these eight, which were not chosen with reference to our planets, constrain the orbit through the stellar density or the stellar mass and radius with the stellar parameters' own error as the width, and leaves the impact parameter free. That is a prior on a/R\* that scales with how well the star is known, which Firefly's 20% of the archive value (or 5% by `a_prior_width`) does not; it is the nearest published practice to the 'density prior' idea for the shallow planets of the roadmap. It does not show that it fixes them: no paper here compares two widths on the same data.

## What each paper did, by parameter

### Orbit shape: eccentricity
Fixed at zero in every fit that was read; a reason or a test is given in three of them.
- Hayes et al.: "For all five systems, we assume circular orbits" (case-study introduction).
- A-thano et al. (all three): e fixed at 0 in the prior tables (WASP-43 b Table 4, HAT-P-26 b Table 5, WASP-11 b Table 3).
- Carter et al.: "the nominal joint fit ... had eccentricity fixed to 0 (a fit leaving the eccentricity as a free parameter ... constrains it at e < 0.039 with 99% credibility; the rest of the posterior parameters being consistent at 1-sigma)".
- Feinstein et al. (transitspectroscopy pipeline): e fixed to 0. Alderson et al.: P and e fixed in the pipelines that say so.
- Faedi et al.: "we decided to adopt no main-sequence prior and circular orbit", after testing.
- Kreidberg et al.: zero eccentricity "because the secondary eclipse time ... is consistent with a circular orbit".
- Gillon et al.: P and e kept at the discovery values (0.813475 d and 0) in some analyses; in others ecos(w) and esin(w) are jump parameters.

### a/R\*, inclination, impact parameter
| Paper | Form | Width | Where the centre came from |
|---|---|---|---|
| A-thano, WASP-43 b | i uniform (80, 84) deg; a/R\* uniform (4, 6) | 4 deg; 2 | "set to the values in Hellier et al." |
| A-thano, HAT-P-26 b | i Gaussian 88.0 +- 0.5 deg; a/R\* Gaussian 13 +- 1 | 0.5 deg; 1 | "set to the values in Hartman et al." |
| A-thano, WASP-11 b | i uniform (86, 90) deg; a/R\* uniform (11, 14) | 4 deg; 3 | "set as the values in Bakos et al." |
| Hayes et al. | a/R\* Gaussian, i Gaussian clipped at 90 deg (Appendix A, WASP-127 b) | not stated in the text read | the discovery or earlier paper of each system |
| Feinstein et al. (juliet) | a/R\* ~ N(11.37, 0.5^2); b ~ truncated N(0.447, 0.1^2) on 0 to 1 | 0.5 (about 4%); 0.1 | "following the work of" a reference; "the variances are large to account for the variation of these parameters in the literature between different authors" |
| Feinstein et al. (chromatic_fitting) | M\* N(0.934, 0.056^2), R\* N(0.932, 0.014^2); b uniform 0 to 1.146 (b <= 1 + Rp/R\*) | stellar values | the host star, so a/R\* follows |
| Carter et al. | no a/R\* or i prior: stellar density log-uniform 0.1 to 10 g/cm^3; b truncated N(0.45, 0.1^2) on 0 to 1 | very wide; 0.1 | b "centered at the value reported in Maciejewski et al. 2016" |
| Alderson et al. | mostly "wide uniform" priors on a/R\*, i, T0; one pipeline a Gaussian on a/R\*; several fix a/R\* and b to the broadband fit for the spectra | wide | n/a |
| Rustamkulov et al. (FIREFLy) | "uniform priors with extremely wide bounds that encapsulate the limits of physicality to ensure that there is no bias introduced by the prior" | as wide as physics allows | n/a |
| Gillon et al. | jump parameters dF, b', W (duration), T0 with uniform priors; the stellar density follows | none on a/R\* or i | stellar mass and Teff priors from the discovery paper |
| Kreidberg et al. | i, a/R\*, T0 fixed in the spectroscopic fits: 82.1 deg, 4.872, 2456601.02748 | fixed | "based on the best fit to the band-integrated ('white') transit light curve" |

### Planet to star radius ratio
Uniform in every case where a form is stated. Windows: (0.14, 0.17) WASP-43 b, (0.06, 0.08) HAT-P-26 b, (0.11, 0.15)
WASP-11 b (A-thano et al.); (0, 0.2) and flat (Feinstein et al., two pipelines), normal N(0.146, 0.05^2) in a third;
(0, 0.3) per light curve (Carter et al.); "wide uniform" (Alderson et al.). The A-thano windows are about +-10 to +-15%
wide on each side of their middle (0.14 to 0.17, 0.06 to 0.08, 0.11 to 0.15).

### Period and mid-time
| Paper | P | t0 |
|---|---|---|
| A-thano, WASP-43 b | Gaussian 0.813474 +- 1e-6 d | Gaussian 2457423.45 +- 0.002 (value from Ivshina and Winn) |
| A-thano, HAT-P-26 b | fixed 4.234516 (Hartman); with the TTV mode on | Gaussian 2455304.65122 +- 0.01 |
| A-thano, WASP-11 b | Gaussian 3.722479 +- 1e-6 d | Gaussian 2456263.57 +- 0.002 |
| Hayes et al. (TTV mode) | fixed at the value of a first run without TTVs, "this step should always be used" | Gaussian with the first run's value as mean and width 0.007 d |
| Hayes et al. (batched mode, WASP-96 b) | second run: priors from the inverse-variance-weighted results of all batches leaving one out, their union | same |
| Carter et al. | Gaussian centred on the Maciejewski value 4.0552765 d, width **1 minute**, "significantly larger ... to allow for possible time-stamp mismatches between different BJD standards in the literature" | Gaussian, width 0.1 d, centred on the G395H observation |
| Feinstein et al. | fixed | N(2459787.56, 0.02^2) in one pipeline, N(2459787.5, 0.2^2) in another |

### Limb darkening
| Paper | Practice |
|---|---|
| Hayes et al. | LDTk-informed likelihood ("coupled"), with an uncertainty multiplier of 10 "for all five systems", "based on comparison of results from different grids in ExoCTK"; quotes Chen et al. 2018, who used "a Gaussian prior of width 0.1" around ATLAS9 values; the paper advises coupled mode "whenever feasible" |
| A-thano, HAT-P-26 b | coupled mode, priors from LDTk for each filter |
| A-thano, WASP-43 b | for the timing step, "custom" mode with prior values from ExoCTK per filter |
| Feinstein et al. | normal priors around ExoTiC-LD (3D model) values with sigma 0.05 (white light) or 0.1 (spectral bins), truncated 0 to 1 |
| Ahrer et al. | fits with every coefficient fixed to ExoTiC-LD "could result in a biased planet spectrum"; they fit the quadratic law with one or both coefficients free and recommend that approach |
| Rustamkulov, Alderson, Carter | uninformative or uniform priors (Kipping q1, q2 uniform 0 to 1 in Carter) or fixed non-linear values in some pipelines |
| Gillon et al. | normal priors from Claret and Bloemen tables, for example I+z u1 N(0.440, 0.035^2), u2 N(0.180, 0.025^2); Gunn r' u1 N(0.625, 0.015^2), u2 N(0.115, 0.010^2) |
| Kreidberg et al. | a linear coefficient, free per channel |

### Detrending, noise and jitter
- Hayes et al. and A-thano et al.: second-order polynomial per curve (TESS, JWST, ground); Eq. 29 for HST; an error-rescaling term f_e as in the emcee documentation (Hayes et al., the method section).
- Feinstein et al.: second-order polynomial in time with a fixed zero constant term and normal priors on the two coefficients (the width is garbled in the extracted text); jitter log-uniform 10 to 1000 ppm; a Gaussian process (Matern 3/2) in another pipeline.
- Carter et al.: a jitter per light curve log-uniform 0.1 to 10,000 ppm; flux normalisation N(0, 1e5 ppm); a Matern 3/2 Gaussian process on most JWST and the TESS curves, with amplitude log-uniform 0.01 to 100 ppm (0.001 to 100 for TESS) and timescale 0.01 to 100 days; a linear slope and a step regressor for G395H.
- Alderson et al.: jitter log-uniform 10 to 1000 ppm in one pipeline; a slope and a "jump" regressor for the mirror tilt.
- Hartman et al.: errors rescaled so that the out-of-transit chi-squared per degree of freedom is 1.

## Observations (mine, not the papers')

1. **Circular orbits are universal here.** Every fit read fixes e at 0, and the two that tried a free e (Carter) or a main-sequence-constrained e (Faedi) kept the circular orbit. This supports the circular default of ADR 0020 for fits with JWST, HST or external curves, and it is evidence about what a TESS-only default should be (roadmap, TESS improvements).
2. **Firefly's inclination prior is much wider than any paper's here; its a/R\* prior is wider by a smaller factor.** For HAT-P-26 b Firefly's inclination prior is 88.6 +- 17.7 degrees against A-thano et al.'s 88.0 +- 0.5 (35 times), and against their other windows (4 degrees wide, about +-1.2 as a standard deviation, on an inclination near 82 degrees where Firefly's 20% is about 16) it is about 14 times wider. Its a/R\* prior is a Gaussian of 20% against 13 +- 1 (7.7%, so about 2.5 times wider) and against the windows (4, 6) and (11, 14), which are about as wide as Firefly's prior or somewhat narrower. The papers' windows are narrow and centred on the discovery paper's value. None of the papers explains how a width was chosen; the widths are not derived from a rule. ADR 0026 (the inclination width) therefore has no published rule to follow, only published practice.
2a. **Correction and addendum (2026-12-19, from the Manchester thesis's reproduction of the TransitFit paper, `docs/literature.md`; Tables B.1 and C.1 read in full, the rest by agents).** Observation 2 compared Firefly with the SPEARNET tables only. The TransitFit authors' own WASP-127 b table (heterogeneous ground-based curves) has an inclination prior of 87.88 +- 17.576 degrees, **exactly 20% of the value, truncated at 90**, a t0 width of 0.007 d and a period width of 1e-3 P: Firefly's rules are that table's, not an invention, and they were chosen there "to be conservative". Their TESS case (WASP-126 b) used 88.53 +- 0.917 (1%) on the inclination, 8% on a, a circular orbit and the same t0 and P widths. So the practice of the code's authors is two-faced by data type, and Firefly applies the heterogeneous-ground width to TESS-only planets. That does not make the 20% right for TESS (the shallow-planet fits, ADR 0040), but it is the published precedent for the number.
3. **Those narrow priors are not independent of the value they are compared with.** The A-thano tables say the prior centres are "set to the values in" the discovery paper, and the results are then compared with that same paper. A fit with a narrow prior at the published value cannot disagree with it by much. This is the circularity the roadmap warns about ("compare with independent data"), and it applies to using SPEARNET results as targets.
4. **The JWST groups chose wide or uninformative priors on purpose** (Rustamkulov: "no bias introduced by the prior"; Feinstein: variances "large to account for the variation of these parameters in the literature") and then fixed the orbit from the broadband fit for the spectroscopic fits. The two schools differ: SPEARNET narrows by the discovery paper, the JWST groups widen to avoid bias.
5. **Joint fits with shared orbital parameters have a precedent**, in Carter et al. (TESS, NGTS, seven JWST curves and radial velocities in one dynesty run, 84 free parameters). CLAUDE.md, ADR 0001, `docs/jwst-fitting-research.md` and example 04 said none was found; they are corrected. Carter et al. (the released `priors.dat` confirms the 0.0007 d width) also left the period prior one minute wide on purpose, to absorb time-stamp mismatches; Firefly narrows it to the archive error (ADR 0004), which is the opposite choice for the same worry.
6. **The error-scaling limits match.** Firefly's `error_scaling` jitter is log-uniform from 1e-7 to 1e-2 of the flux (0.1 to 10,000 ppm); Carter et al. used 0.1 to 10,000 ppm per curve. The two ranges are the same if their ppm are ppm of the normalised flux, which was not checked.
7. **The multiplier of 10 on the limb-darkening uncertainty is confirmed from the raw text** (Hayes et al., case-study introduction), including that it was used "for all five systems", TESS and ground included. The source of the 10 is a comparison of ExoCTK grids, not a calibration against data. Ahrer et al. report that fixing it at model values biased their spectrum, and Feinstein et al. fit it with narrow priors (0.05 to 0.1) around model values.
8. **Kreidberg 2014's geometry is now in the register** (a/R\* 4.872, i 82.1, t0 2456601.02748, P 0.81347436), read in its own text and equal to the column of Hayes Table 6. They were fixed values taken from a white-light fit, not fitted values with errors.

## Gaps, and what to read next

- **Papers chosen by an independent rule: eight added on 2026-12-19 (the second pass above); the stage 2 table still needs three per prior row, and these eight have no limb-darkening width or detrending in common to tabulate.** The first pass's next step was: a sample of transit-fitting papers drawn without reference to our planets (for example the first N results of an ADS or arXiv search for "transit light curve" with TESS, by a rule written down first), and the stage 2 table needs three such papers per prior row.
- **Not read:** Ahrer et al.'s prior tables (needs the PDF figures or the journal's HTML); the widths of the Hayes et al. priors if they are in a table; the WASP-11 b TransitFit text; Patel and Espinoza 2022 and Kreidberg et al. 2018 (cited in ADR 0031 and the register, read there from raw text, not for this survey); Bakos et al. for HAT-P-10 b, Hartman's own priors and the Hellier values the SPEARNET papers centred on.
- **Not asked of any paper yet:** how a prior width on a/R\* or i should scale with the quality of the discovery data, and whether any paper compares two prior widths on the same data. The stage 2 rules need exactly that, and this pass found no paper that does it.
