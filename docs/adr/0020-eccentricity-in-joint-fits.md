# 0020: When a fit should let the eccentricity vary

- Status: Accepted (2026-12-10: the project owner chose scope (b) below). **Acceptance test 5 was met in one
  of two runs** (2026-12-11), the failed run having the same inputs as passing ones; see Verification.
- Date: 2026-12-10

## Feature
A rule for whether `e` and `omega` are fitted or fixed in fits that go through `MultiRetrieval` (anything
including JWST or external curves). Today Firefly frees both whenever the archive gives a non-zero `e`, with
Gaussian priors whose widths are half the value (`PriorBuilder._fit_rows`, `_w_width`).

On HAT-P-26 b (TESS + NIRISS + ground + HST, ADR 0014) that default failed twice (runs C and C2: e 0.49 and
0.50, omega 13.5 and 11.0, a/R\* 9.1 and 9.3). With `e` fixed at 0 and the data ephemeris on, it converged
twice (B and B2: a/R\* 12.29 and 12.22, against the paper's 12.51 +- 0.07).

## What the literature says
Numbers are in `docs/reference-values.csv`.

1. **A transit light curve alone does not measure eccentricity.** `e` and the stellar density "depend
   degenerately on transit light curve observables" (Dawson & Johnson 2012, Sec. 1); the constraint needs an
   independent stellar density (the same paper; Van Eylen & Albrecht 2015, Sec. 1). TransitFit has no stellar
   density prior, so in our fits `e` is held only by its own prior, by radial velocities we do not fit.
2. **A small measured eccentricity is biased away from zero**, and is significant at 95% only if
   e >= 2.45 sigma (Lucy & Sweeney 1971, as quoted by Bonomo et al. 2017, Sec. 3).
3. **When it is not significant, a circular orbit is common practice, but the papers that argue it from the
   population do not cover small, wide-orbit-to-radius planets like HAT-P-26 b.** Anderson et al. 2011
   (Sec. 4.3 and 6.1) impose it, arguing for short-period planets of about Jupiter's mass. Bonomo et al. 2017
   call it reasonable when radial velocities do not constrain `e`, **for Mp/Ms below about 0.002 and a/Rp below
   about 100**. HAT-P-26 b has Mp/Ms 0.00006 but **a/Rp 158** (from the NASA row), outside that range. The case
   for a circle for this planet is its own data (next section), not the population.
4. **The cost, from the same sources:** fixing `e` makes the other uncertainties too small (Anderson Sec. 6.1;
   Bonomo makes the same point). Hartman et al. 2011 declined to fix it for HAT-P-26 b because some hot
   Neptunes are eccentric.

So there is agreement on the method (fit eccentricity when something measures it; a circle is the usual
assumption when nothing does, with errors that are conditional on it), not a law that short-period orbits are
circular, and the population argument does not reach every planet.

## HAT-P-26 b in particular
- Radial velocities: e = 0.124 +- 0.060 with a stellar-age constraint, 0.24 +- 0.12 without, 95% upper limit
  0.22, "not able to claim a significant eccentricity" (Hartman Sec. 4.3). Knutson et al. 2014: 0.14 (+0.12,
  -0.08). Neither reaches 2.45 sigma.
- **Spitzer secondary eclipse: phase 0.5011 (+0.0007, -0.0009)**, e cos omega = 0.0017 +- 0.0011 (Wallack et
  al. 2019, Table 3). Predicted by `batman` (`get_t_secondary`) for our fits:

  | Orbit | Eclipse phase | From the measurement |
  |---|---|---|
  | B, B2 (circular) | 0.5000 | 1.2 sigma |
  | C (e 0.492, omega 13.5) | 0.794 | about 420 sigma, 30 hours late |
  | C2 (e 0.497, omega 11.0) | 0.799 | about 430 sigma, 30 hours late |
  | the archive prior's centre (e 0.12, omega 46) | 0.553 | about 74 sigma |

  The sign convention was checked: with Knutson's e = 0.342 and omega = 199.1 for HAT-P-17 b, `batman`
  puts the eclipse at phase 0.297 against Wallack's 0.2997 (180 degrees out would give about 0.70), and
  TransitFit passes `w` to `batman` unchanged.

  **The C solution is excluded by independent data.** It is not a second possible orbit. What the free
  eccentricity was absorbing (this planet's timing variations, offsets between instruments, or the
  ephemeris) has not been isolated.
- A-thano et al. 2023 (SPEARNET, TransitFit, Table 5) fix e = 0 for this planet.

## What Firefly's prior is made of
- The NASA row gives e = 0.12 +- 0.06 (Hartman) with omega = 46 +33 (Knutson): two different analyses.
- The prior widths are `ecc * 0.5` and `w * 0.5`, not the archive's errors. For `e` the two coincide here by
  chance. For omega the prior is 46 +- 23 while the published uncertainties are +33/-71 (Knutson) and 165
  (Hartman).

## Decisions (proposed)
1. In `MultiRetrieval`, **fix e = 0 and omega = 90 when the archive gives an eccentricity error and e is less
   than 2.45 times it.** With no error, nothing changes from today: absence of a number is not evidence of a
   circle.
2. **Where the error comes from: the `nasa` archive only** (the default; its table supplies the upper error,
   `pl_orbeccenerr1`). With the others the rule does nothing, and the run says so. `eu` and `org` keep no
   eccentricity error (`firefly/archive.py`). `all` would average the errors of different analyses. The
   **SPEARNET tables are Firefly's own transit fits** (`append_summary` in `retrieval.py` writes them), which by
   point 1 above cannot measure `e`: the coupled and uncoupled tables give GJ 143 b 0.17 +- 0.05 and
   0.39 +- 0.05. Their errors would pass the test without being a detection.
3. `fit_eccentricity=None` applies the rule. `True` uses the archive's `e` and `omega` priors as before this
   change (so it cannot free a planet whose archive `e` is 0 or missing: there is no prior to build). `False`
   fixes the orbit as circular. A priors file that already exists is used as it is, whichever is passed, and
   the run says so.
4. The run prints one line saying which was chosen, the archive value that decided it, and that the
   uncertainties assume it.
5. `mission='tess'`, and `priors()` called by hand, are not changed. The prior widths of eccentric planets (half the value) are not changed
   here: using the archive error instead is a separate, untested change.

**Scope, for the project owner.** Counted on the cached NASA table (6476 planets, 1799 with `e` free today, 66
of them without an error):

| Scope | Planets that become circular | Published support | HAT-P-26 b |
|---|---|---|---|
| (a) not significant **and** inside Bonomo's range | 85 | yes | **not covered** (a/Rp 158): the failing fit stays failing |
| (b) not significant, any planet | 896 | the significance test only; no population support for the 763 outside the range (48 more cannot be placed) | fixed |
| (c) no new default; only `fit_eccentricity` and a printed notice | 0 | nothing to support | the user must act |

The recommendation is (b): it is the only default that fixes the observed failure, it only affects fits with
JWST or external curves, it can be switched off, and it says what it did. Its weakness is the 763 planets with
no population argument behind them.

Rejected: **narrowing the prior** (the C runs moved `e` about 6 prior sigma, and the prior's own centre is
excluded by the eclipse); **only warning after the fit** (the user still gets the wrong geometry after hours);
**always fixing e = 0** (wrong for planets with a measured eccentricity).

## Expected behaviour
With JWST or external curves, one line under the priors table, when the archive's orbit is eccentric:

| Case | The line starts |
|---|---|
| not significant | `Eccentricity fixed at 0 because the archive's e = ... is under 2.45 times its error` |
| significant | `Eccentricity fitted: the archive's e = ... is at least 2.45 times its error` |
| no error in the archive row | `Eccentricity fitted: the archive gives e = ... with no error to test it against` |
| `eu`, `org`, `all`, `spearnet` | `Eccentricity fitted: the '...' archive has no measured eccentricity error` |
| `fit_eccentricity=False` | `Eccentricity fixed at 0 because fit_eccentricity=False` |
| a priors file already exists | `... already exists and is used as it is, with its own eccentricity` |

Nothing is printed for a planet the archive has as circular, or with `fit_eccentricity=True`. A TESS-only run
given `fit_eccentricity` says it does not apply. Any value but None, True or False raises before anything runs.

## Acceptance test (written before the work)
1. From the real HAT-P-26 b archive row, `MultiRetrieval` writes `ecc` fixed 0 and `w` fixed 90.
2. A real row with a significant eccentricity (e >= 2.45 sigma) stays free with today's priors, and so does a row
   with no eccentricity error.
3. `fit_eccentricity=True` and `False` override both.
4. TESS-only parity is unchanged.
5. The HAT-P-26 b fit with the new default and **no hand-edited priors** converges by the ADR 0014 criteria
   (folded batches within 3 sigma; joint a/R\* within 2 sigma of 12.51 +- 0.07).

Wrong if: any of these fails, or a planet with a published significant eccentricity ends up fixed.

## Update 2026-12-16 (0.28.4): an omega of 90 that the archive states
`fill_missing` took any omega of 90 as "no omega" and circularised the orbit, which also overrode `fit_eccentricity=True` for a planet whose omega
really is 90. In the NASA table 20 rows have e above 0 and omega exactly 90, and only 2 state an error for it, so for 18 the 90 is the archive's placeholder (the
sentinel was right for them). Now an omega is known if it is finite, not 0, and, when it is exactly 90, has a stated error; a known omega keeps its eccentric prior
(`w` Gaussian with half its value as the width, `ecc` Gaussian). No scoreboard planet is affected. An omega that is missing (407 rows with e above 0) or 0 (16) still
means a circular orbit, because a fitted omega needs a width rule that has not been chosen.

## Sources
Read (raw text extracted from the arXiv PDF, the sections named; ids checked against the arXiv API
2026-12-10): Hartman et al. 2011 (arXiv:1010.1008), Knutson et al. 2014 (arXiv:1312.2954, Table 7), Wallack et
al. 2019 (arXiv:1908.00014), Bonomo et al. 2017 (arXiv:1704.00373; HAT-P-26 b was not found in its PDF text or
its ar5iv HTML, so what Wallack cites it for was not checked), Anderson et al. 2011 (arXiv:1105.3179), Dawson & Johnson 2012
(arXiv:1203.5537), Van Eylen & Albrecht 2015 (arXiv:1505.02814, introduction), A-thano et al. 2023
(arXiv:2303.03610, SPEARNET).

Not read: Lucy & Sweeney 1971 (not on arXiv; quoted through Bonomo and Hartman). Downloaded but not used:
Eastman et al. (arXiv:1206.5798, 1907.09480) beyond a passage on parameterisation, Kipping 2013
(arXiv:1306.4982), Carter et al. 2008 (arXiv:0805.0238).

No published support: applying the 2.45 sigma rule **automatically from an archive row**. The papers apply it to
their own posteriors, and an archive row can mix analyses, as this one does.

## Verification
- `tests/test_eccentricity.py`: acceptance 1 to 3 on three real NASA archive rows
  (`tests/fixtures/nasa_eccentricity_rows.csv`, independent data), plus the archive gate, the boundary, an
  existing priors file and the TESS path. 11 of 11 deliberate breakages of the rule were caught.
- The threshold is tied to the reference register (`bonomo_ls`).
- Acceptance 4 (2026-12-10): parity 54 of 54. The rest of the suite: 380 passed and 1 failed, the test that
  lists the arguments of `priors()`; it passes with the new argument added.
- Acceptance 5, run 1 (2026-12-10, 76 min, no traceback): **fails**. The folded batches agree (2.8 sigma, just
  under the limit of 3) but the joint a/R\* is 11.77 +- 0.13, 5.0 sigma from the paper's 12.51; i 87.21. 
- Acceptance 5, run 2 (2026-12-11, 76 min, no traceback): **passes**. The batches agree (0.5 sigma at most) and the
  joint a/R\* is 12.28 +- 0.14, 1.5 sigma from the paper; i 87.56 (2.2 sigma; the inclination is not part of the
  criterion). **So acceptance 5 is met in one run of two: not reliably met.**
- Acceptance 5 with the folding fix (ADR 0022, 2026-12-11, two runs, default priors, Firefly 0.22.0 plus the TransitFit
  fork): **met in both**: a/R\* 12.459 and 12.455 (0.3 and 0.4 sigma from the paper), batches within 0.9 sigma. Counting
  the earlier runs, the default fit passed 1 of 2 before the fix and 2 of 2 after it.
  - The rule did what it should: the saved priors file matches that of the hand-edited runs B and B2 value for
    value, the ground data file is identical and the curve-sampling seed is the same. So identical inputs have
    now given 12.29, 12.22, 11.77 and 12.28: **3 of 4 pass** (with `e` free, 0 of 2).
  - As written, this test measures how reliably the fit samples as much as it measures the rule. The pass mark is
    left as it was. A likely cause of the scatter is in ADR 0014 (the JWST curve's folding offset).

## What would make this wrong
- **Upper limits are fitted as measurements.** NASA marks an upper limit with `pl_orbeccenlim`, which Firefly
  does not download. Of the 66 planets with a free `e` and no usable error, 47 are upper limits and 2 lower
  limits (TAP query of `pscomppars`, 2026-12-10). The rule keeps them free, although an upper limit is the
  clearest non-detection. Fetching the flag changes the archive download and is left to a follow-up.
- A planet with a real but poorly measured eccentricity would be fitted as circular, biasing a/R\*. The option
  in decision 3 is the way out; the printed line tells the user it applies.
- The evidence that fixing `e` repairs the joint fit is **one planet, which has timing variations**. A second
  planet without them has not been tried.
- **Fixing `e` is not enough on its own.** With `e` fixed and the data ephemeris (ADR 0015) off, the same fit
  failed twice (A: a/R\* 7.32; A2, 2026-12-10: 9.75, batches 11 sigma apart in a/R\*). With both, it converged
  twice (B, B2). The rule relies on `data_ephemeris` staying on, which is the default.

**Correction, 0.42.1 (2026-12-22).** Where the eccentricity is fitted, an archive omega below zero is now given to TransitFit as the same angle from 0 to 360, because TransitFit takes the absolute value of the omega it samples ([the review](../review-2026-12-22.md), item 2).
