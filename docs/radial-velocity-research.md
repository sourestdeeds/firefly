# Radial velocities beside the transit fit: what we could do with them

Research note of 2026-12-22, with a prototype. Nothing here is in Firefly; the proposal is [ADR 0064](adr/0064-radial-velocities.md). Values and passages were read in the papers' own text on that day unless
marked; "ours" marks our own arithmetic or fits. The prototype and its logs are outside the repository, in `~/DEV/firefly-runs/agents_1222/rv`.

## The answer

**What we could do.** Fit the star's public velocities first, in seconds to two minutes for one planet, then give the eccentricity and its direction to the transit fit. That yields three things Firefly does not have:

1. **The right a/R\* and inclination for eccentric planets.** This is worth the most. A TESS-only fit assumes a circle (ADR 0039). An eccentric transit is fitted by a circle to a few parts per million, so nothing in the light curve or in our checks would show the mistake. In the NASA archive's default rows, 189 planets with a transit fit have a significant eccentricity that puts a circular a/R\* off by more than 3%, 129 by more than 10% and 83 by more than 20%.
2. **The planet's surface gravity without the star's mass, and its mass and density with it.** New results, at almost no cost once K is known. 1,367 planets with a transit fit have a measured K in the archive.
3. **An honest error on a/R\* for the rest.** A circular fit leaves the uncertainty of `e` out.

**What it would not do.** It would not settle HD 3167 b's changing a/R\* or 55 Cnc e's wrong geometry. The velocities say those orbits are nearly circular, which rules out eccentricity as the reason, and beyond that they say nothing about a/R\*. The star's density does (ADR 0051), and for HD 3167 b most of it is which sample of the posterior is reported (ADR 0063, found the same day).

**What it costs.** No new dependency. A module that finds and cleans the velocities (most of the work: every source had a trap), a small velocity fit, and a rule for when an eccentricity is real. **Our first rule failed its test**: on twelve planets it called one circular planet (WASP-19 b) eccentric.

**The cheapest step needs no velocities at all.** For most of the 189 planets the archive already gives `e` and w, and ADR 0039 throws them away. Using them when they are significant would be a small change, and would give most of benefit 1.

**Recommendation:** first that step (its own ADR), then velocities as a stand-alone result (K, `e`, w, gravity), then as an option in the fit. Not a joint likelihood.

## 1. What it would give, in numbers

### Eccentricity and a/R\*

For a transit, a/R\* only appears multiplied by g = (1 + e sin w)/sqrt(1 - e²) (Dawson and Johnson 2012, arXiv:1203.5537, Eq. 3 to 5), so a circular fit returns g times the true value, and a density wrong by g cubed (Eq. 6). We fitted circular models to noiseless eccentric transits (ours, `transit_side.py`, limb darkening known, geometries close to the published ones):

| Orbit | a/R\* put in | circular fit | divided by g | Rp/R\* | inclination | largest misfit |
|---|---|---|---|---|---|---|
| HAT-P-2 b (e 0.51, w 187.5) | 8.99 | 9.72 (+8.2%) | 8.96 | unchanged | 86.72 becomes 87.58 | 2.5 ppm |
| the same with the transit at periastron | 8.99 | 15.61 (+74%) | 8.89 | unchanged | 86.72 becomes 89.01 | 3.3 ppm |
| XO-3 b (e 0.28, w 349) | 7.05 | 6.96 (-1.3%) | 7.05 | unchanged | 84.11 becomes 84.19 | 1.6 ppm |
| WASP-18 b (e 0.008, w 262) | 3.49 | 3.47 (-0.7%) | 3.49 | unchanged | 84.10 becomes 84.02 | 0.4 ppm |

Two things follow. **Rp/R\* does not need the velocities**; a/R\*, the inclination and anything built on them do. And where g is far from 1, the circular a/R\* also fights its own prior, which is centred on the archive's true value and 20% wide: 83 planets are more than one such width away and 21 more than three. HD 17156 b (g 2.1) is one of them. We have not run such a fit.

The archive counts (ours, `archive_sweep.py`): 4,807 planets with a published a/R\* or Rp/R\*; 735 default rows give `e` with an error; 264 are at least 2.45 errors from zero, 235 of them with w. For the 471 that are not significant the median error of `e` is 0.056, which is about what a circular fit leaves out of the fractional error of a/R\* when the orbit's direction is unfavourable.

### The degenerate planets

To turn the published a/R\* into ours with a circular model, the orbit would need (ours):

| Planet | published | ours | least `e` needed | velocities say |
|---|---|---|---|---|
| HD 3167 b | 4.48 | 2.5 to 3.2 | 0.32 to 0.53 | under 0.1 (Bourrier et al. 2022, archive row); ours below |
| 55 Cnc e | 3.52 | 2.6 to 3.0 | 0.16 to 0.29 | 0.05 +- 0.03 (Bourrier et al. 2018, arXiv:1807.04301) |

With our own velocity posterior for HD 3167 b, a circular fit at 2.5 to 3.2 never reaches 4.45 (0 of the draws). So eccentricity is not the explanation, and a joint fit with velocities would still have the same long posterior: K, P and `e` fix the planet's gravity given a/R\*, but do not fix a/R\*. What narrows it is a density of the star, which is ADR 0051; the values 2.5 to 3.2 themselves are samples from the tail of that posterior (ADR 0063). The two are complementary: **for an eccentric planet the star's density can only be used once `e` and w are known.**

### Gravity, mass, density

g_p = (2π/P) sqrt(1 - e²) K / (r_p² sin i), with r_p = Rp/a (Southworth, Wheatley and Sams 2007, arXiv:0704.1570, Eq. 4): no stellar mass or model. They got 9.28 +- 0.15 m/s² for HD 209458 b, "an order of magnitude more precise than the best available measurements of its mass, radius and density". Ours, from archive rows (Hoyer et al. 2016, Bourrier et al. 2022 and Pál et al. 2010 for the geometry; Bonomo et al., Christiansen et al. and our own fit for K):

| Planet | gravity (m/s²) | share of the error from K, Rp/R\*, a/R\* | together |
|---|---|---|---|
| WASP-43 b | 46.4, log g 3.667 (Gillon et al. 2012, arXiv:1201.2789: 3.672 +0.013 -0.012) | 0.9%, 0.5%, 0.9% | 1.4% |
| HD 3167 b | 18.3 | 7.1%, 8.4%, 2.4% | 11% |
| HAT-P-2 b | 160 | 1.0%, 1.7%, 8.7% | 9% |

Gravity goes as (a/R\*)², so a wrong a/R\* shows at once: HD 3167 b at a/R\* 2.75 would have 0.38 times the gravity. Mass and density need the star's mass and radius as well; the archive's best K has a median error of 10%, under 5% for 366 planets.

### The ephemeris

Weak. With the transits' period and a free time, the velocities alone give the transit time to 0.4 minutes for WASP-18 b, 1.3 for WASP-43 b, 14 for HD 3167 b and 18 for HAT-P-2 b (ours). Transit timing does far better. It can only confirm which phase the transit is at when an ephemeris has gone stale (ADR 0058, 0060). A small spurious eccentricity shifts it: HD 3167 b came out 38 +- 14 minutes late.

## 2. How others do it

| Code | How velocities enter | What was read |
|---|---|---|
| EXOFASTv2 (Eastman et al. 2019, arXiv:1907.09480) | One likelihood for transits, velocities and the star; offset, jitter variance, slope and quadratic term. "for eccentric systems, [assuming a circle] either introduces a large systematic error in the stellar parameters or forces us to decouple the planet and star" | Sections 2 and the eccentricity parameterisation |
| juliet (Espinoza et al. 2019, arXiv:1812.08549) | One likelihood, nested sampling; a jitter per instrument, offsets, trends, Gaussian processes; samples the star's density instead of a/R\*, which several planets must share | Section 2.4 and the joint model |
| allesfitter (Günther and Daylan 2020, arXiv:2003.14371) | One likelihood, MCMC or nested sampling; jitter; optional normal prior on the star's density for each planet | Sections 4.5 to 4.8 |
| exoplanet (Foreman-Mackey et al. 2021, arXiv:2105.01994) | A toolkit for building joint models in PyMC3 | first pages |
| RadVel (Fulton et al. 2018, arXiv:1801.01947) | Velocities only; offset and jitter per instrument; P, Tc, √e cos w, √e sin w, K | Section 2 |
| PyORBIT (Malavolta et al. 2018, arXiv:1801.03502, K2-141) | In that paper, velocities and light curve together to share the activity model, then again without the light curve with its results as priors | the velocity analysis |

**One likelihood or one after the other?** Codes offer the first; papers use both. Bonomo et al. 2017 (arXiv:1704.00373) refitted 231 giant planets' velocities with the transit's period and time as Gaussian priors. Christiansen et al. 2017 (arXiv:1706.01892) fitted HD 3167's transits and velocities separately, Gandolfi et al. 2017 (arXiv:1706.02532) together. Carter et al. 2024 (arXiv:2407.13893, read earlier) had velocities in the same dynesty run as fourteen light curves, and fixed `e` at 0. **We found no paper that fixes the velocities' `e` and w in a transit fit**; the argument for it is ours (Section 3).

What a careful velocity fit needs, from the same papers: an offset and a jitter for each instrument; velocities within the transit left out; a trend, or a second orbit, when there is an outer body (HAT-P-2: de Beurs et al. 2023, arXiv:2309.03256, chi-squared per degree of freedom 2.8 without it and 1.04 with it); all planets of a system together; and activity where it matters (55 Cnc: five planets and a magnetic cycle of about 15 m/s; Bourrier et al. 2018 put the difference of several hundred days between their period for the outermost planet and earlier ones down to that cycle).

**Two ways to be fooled by `e`:**
- **Tides on the star** look like an eccentric orbit with w = 270 degrees and e K equal to the tidal amplitude (Arras et al. 2012, arXiv:1107.6005, Eq. 23 and 24; 32 m/s predicted for WASP-18 b against e K of 15). Yee et al. 2020 say the same of WASP-12 b (ADR 0039).
- **Small planets.** HD 3167 b's velocities gave Gandolfi et al. e = 0.112 +- 0.024, 4.7 errors from zero, and they kept the circle, because circular orbits give such a value 7% of the time with those observing dates.

**The sign of w.** Codes differ by 180 degrees (Householder and Weiss 2022, arXiv:2212.06966). It turns g into roughly 1/g. Of 57 planets in the archive with two or more significant rows, two have rows about 180 degrees apart (ours): HAT-P-11 b (355, 19, 342, 28 and 192) and TOI-1136 c. A velocity fit of our own has a known convention: ours was checked against batman's, which TransitFit uses.

## 3. Where it could sit beside TransitFit

| Route | For | Against |
|---|---|---|
| **a. Velocities first, `e` and w into the transit fit** (recommended) | No change to TransitFit; the two fits can be checked separately; two parameters fewer when they are fixed | The transit cannot correct `e` and w; needs the correction below for the errors |
| b. Reweight or correct afterwards | Even less: divide a/R\* by g | Fails when the circular fit is held by its prior on a/R\* (g far from 1), and is right only to 0.4 to 1.1% at e = 0.5 |
| c. One likelihood, in the fork | The only route where a transit with a known star density can sharpen `e` | See below |

**Fix `e` and w; do not give them Gaussian priors.** Read from TransitFit 4.3.0's source:
- `_utils.weighted_avg_and_std` combines batches by an inverse-variance average. A prior applied in every batch is then counted once per batch: 0.511 +- 0.003 comes back from five batches as +- 0.0013. This already happens to every fit that frees `e` over several batches.
- Priors are independent (`priorinfo.py`): the correlation of `e` and w is lost (+0.64 for HAT-P-2 b). The effect on g is small: 1.0855 +- 0.009 against +- 0.008.
- `e` and w are returned as absolute values, so w must be given between 0 and 360 and away from 0.

Fixing them avoids all three. Their uncertainty is added afterwards by dividing a/R\* by g over the velocity posterior. For HAT-P-2 b this gave 8.996 +- 0.062 against 8.996 +- 0.061 from refitting for each of 150 draws; no draw differed by more than 0.004 (ours).

**Why not route c.** TransitFit's likelihood loops over light curves (`_likelihood.find_likelihood`) and runs in batches. The velocities would add K, offsets and jitters to each batch and be counted in each. For our TESS fits, where `e` acts only through g, the transit adds nothing about `e` that the star's density does not supply. What a cannot do and c could: use the star's density to sharpen `e`, share an activity model between light curve and velocities, and fit the velocities within the transit (Rossiter-McLaughlin).

## 4. The data

Small read-only queries on 2026-12-22 for WASP-43, HD 3167, 55 Cnc, HAT-P-2 and WASP-18:

| Source | How | What came back | Times | Licence |
|---|---|---|---|---|
| **NASA Exoplanet Archive**, velocity time series | One file per star and paper; a list of 1,071 files (corrected 2026-12-23) for 511 stars (`wget_RADIAL.bat`). **Not in its TAP service.** Numbered by Hipparcos number for our three; the star's name is only in each file's header | HAT-P-2: 5 files; 55 Cnc: 9. No file under WASP-18's number. WASP-43 and HD 3167 have no Hipparcos number and were not looked for | JD, HJD or BJD by file, scale not stated | Asks for its acknowledgement and the original reference |
| **HARPS RVBank** (Trifonov et al. 2020, arXiv:2001.05942), version 2 | One 45 MB file on GitHub, by name or position | 252,615 rows, 5,239 targets: WASP-43 186, HD 3167 52, 55 Cnc 88, WASP-18 73 (as HD 10069) | BJD | CC0 |
| **HIRES** (Butler et al. 2017, arXiv:1702.03571) | VizieR J/AJ/153/208, by name | 55 Cnc 629, HAT-P-2 141; none for the others. Not HD 3167, although HIRES observed it later | BJD | VizieR's page could not be read |
| **Papers' own tables on VizieR** | One catalogue per paper, columns differ | HD 3167: Christiansen et al., 252 velocities (HJD in UTC, 2440000 taken off). WASP-18: Triaud et al. 2010, 60 velocities (in km/s) | by paper | as above |
| **ESO archive** (TAP) | By position (`INTERSECTS`; the `POINT` form is refused at present) | Spectra, not velocities: HARPS 212 for WASP-43, 52 HD 3167, 107 WASP-18, 85 55 Cnc, none HAT-P-2 | | not read |
| **DACE** (`dace-query`, `Spectroscopy.get_timeseries`) | By name | **Nothing: the whole site answered 503 all evening.** Its client says it also holds published velocities. To be tried again before stage 1, since it could replace several of the rows above | not seen | not seen |

VizieR's main server also failed (404 for every page); its mirror at the CfA worked. RVBank and HIRES have 20 or more velocities for 177 transiting hosts (256 planets, 121 of them with no error on `e` in the archive), matched by position within 60 arcseconds (ours).

**Traps found with five stars:**
- RVBank's `RV_drs_nzp` holds a filler of 1e8 m/s in 3,359 rows of 424 targets. One of them sent the prototype's fit of WASP-16 b into a **segmentation fault** inside scipy's clustering (called by dynesty), which no `except` can catch. Fillers must be removed, and the velocity fit run in a process of its own.
- The same observations appear in several files. All 13 HIRES velocities of HAT-P-2 in Bakos et al. and 12 of 14 in Pál et al. are also in Butler et al.; 233 of the 250 in one 55 Cnc file are in another. One file for each instrument, never all.
- Two of the 55 Cnc files count days from 2440000, though their headers only say "JD".
- Velocities within the transit are not flagged: 109 of HAT-P-2's 204.
- HARPS changed in June 2015 and must be treated as two instruments.

## 5. The prototype

`rvfit.py`: Keplerian orbits, an offset for each instrument and a trend (marginalised exactly), a jitter for each instrument, dynesty with 300 to 400 live points. Period and transit time have Gaussian priors from the transits, `e` and w are uniform. Checks: Kepler's equation to 1e-14; the true anomaly against batman's to 2e-7; the marginal likelihood against brute force to 1e-12; of 24 injected orbits, 12 to 20 of the four quantities lie within 68% (16 expected) and 21 to 24 within 95% (23 expected).

| Planet | Velocities used | K (m/s) | `e` | w (degrees) | ln evidence, eccentric over circular | Published |
|---|---|---|---|---|---|---|
| **HAT-P-2 b** | 95 (HIRES 70, SOPHIE 25), quadratic trend, 16 s | 932.5 +- 9 | **0.511 +- 0.003** | 187.5 +- 0.9 | 805 | 938 +- 10, 0.5083 +- 0.0008, 187.0 +- 0.9 (Bonomo) |
| WASP-18 b | 44 | 1816.8 +- 2.4 | 0.0080 +- 0.0012 | 262 +- 4 | 8.7 | 1817.3 +- 2.3, 0.0076 +- 0.0010, 268.7 (Bonomo): a tide |
| WASP-43 b | 146 | 550.3 +- 3.4 | under 0.015 (95%) | | -2.8 | 551.7 +- 4.7, under 0.016 (Bonomo) |
| HD 3167 b | 252, three planets, 132 s | 3.63 +- 0.26 (circular) | 0.119 +- 0.03 | 26 +- 32 | 1.9 | 3.58 +- 0.26, circular (Christiansen, same data) |

The data are largely those the papers used, so this checks our code, not the planets. Two more runs with other seeds agreed to well within the errors for the first three.

**What it would change.** For HAT-P-2 b, a TESS-only run now has `e` fixed at 0 and w at 90, and its a/R\* would come out 1.086 +- 0.008 times too large, as if the star were 28% denser. With the velocities the priors become `e` 0.511 and w 187.5, fixed. In a fit with other missions the archive's row gives `e` a Gaussian prior of +- 0.26, against +- 0.003 measured. WASP-43 b, WASP-18 b and HD 3167 b would stay circular, and WASP-43 b's a/R\* would gain 0.5% of uncertainty, about as much as its published error (4.867 +- 0.023, archive row).

**What moved the answer:**

| Change | Effect |
|---|---|
| Velocities within the transit kept | HAT-P-2 b: g 1.117 in place of 1.086, 3 errors. WASP-18 b: `e` 0.003 in place of 0.008 |
| SOPHIE alone (25 velocities) | HAT-P-2 b: `e` 0.536 +- 0.005 and g 1.004, a confident wrong answer |
| Times 69 s off (UTC taken for TDB) | WASP-18 b: e cos w moves by 0.0023, 4 errors; g unchanged |

### The rule for a real eccentricity, tested on twelve other planets

The rule (2.45 errors, a Bayes factor of 20, not a tide) and its criteria were committed in ADR 0064 before this run (`score_a.py`; one planet and a linear trend for all; HIRES or RVBank). "Bonomo" is the flag in Table 8 of Bonomo et al.: E eccentric, C circular, U undetermined.

| Planet | `e` | errors from 0 | ln evidence | rule | Bonomo |
|---|---|---|---|---|---|
| HD 17156 b | 0.676 +- 0.004 | 163 | 183 | eccentric | E, 0.670 |
| HD 80606 b | 0.9312 +- 0.0004 | 2606 | 396 | eccentric | E, 0.932 |
| WASP-8 b | 0.297 +- 0.021 | 14 | 28 | eccentric | E, 0.306 |
| **WASP-19 b** | 0.031 +- 0.007 | 4.6 | 5.4 | **eccentric** | **C, under 0.015** |
| WASP-16 b | 0.022 +- 0.008 | 2.8 | -0.5 | circular | C |
| HD 189733 b, HD 209458 b, HD 149026 b, WASP-4 b, WASP-80 b | 0.008 to 0.040 | 0.9 to 1.9 | -4.0 to -2.7 | circular | C |
| WASP-6 b, WASP-41 b | 0.059, 0.020 | 1.5, 1.1 | -1.7, -3.3 | circular | U |

- **A1 (the same flag for 11 of 12, no circular planet called eccentric): not met.** WASP-19 b is called eccentric. Two more planets have the flag U, which the criterion did not foresee; they count against it as written (9 of 12).
- **A2 (`e` and w within 3 combined errors): met**, at most 1.4.
- **A3 (K within 3 combined errors for 11 of 12): met**, 12 of 12, at most 1.9.

WASP-16 b, 19 b, 41 b and 80 b were run after the filler values above were removed; the rule was not touched. WASP-19 is an active star with velocities from 23 nights (jitter 10 to 20 m/s). Its false signal is all in e cos w (-0.030 +- 0.007), so g is 1.001 +- 0.010 and a/R\* would not have moved. Two remedies suggest themselves and **neither has been tested**: act only when g itself is away from 1, and use the time of the secondary eclipse, which pins e cos w and which Bonomo et al. used as a prior. Either needs a new set of planets, since these twelve are used up.

## 6. What was not done

- No transit fit was run with these priors: test B of the ADR is for the queue. The claims about a/R\* rest on noiseless light curves and the published relation.
- DACE was not reached. Kipping 2010 and 2014, Pont et al. 2011, Husnoo et al. 2012 and Rajpaul et al. 2015 were not read.
- 55 Cnc's velocities were found and not fitted: five planets and a magnetic cycle is beyond a small automatic fit, and the published `e` answers the question.
- The archive counts take the default rows as they are, w convention included.
