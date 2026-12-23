# 0067: `velocities('<planet>')`: a planet's public radial velocities, fitted by themselves

- Status: Accepted (S1, S2 and S4 met; **S3 not met**: `e` of WASP-14 b is 4.0 combined errors from the published value)
- Date: 2026-12-22

## Feature
Stage 1 of [ADR 0064](0064-radial-velocities.md). `from firefly import velocities` finds the public radial velocities of a planet's host, cleans and caches them, fits an orbit, prints what was found and returns it as a dict: K, `e` and w or the upper limit on `e`, whether the orbit counts as eccentric and why, the planet's gravity where a transit geometry is published, and its mass and density where the star's mass and radius are. It touches no transit fit and changes no prior.

## Scientific basis
The papers are those of ADR 0064, read there. What each supports here:

- **Bonomo et al. 2017, arXiv:1704.00373**, Section 3: the transit's period and time as priors, an offset and a jitter for each instrument, a trend, velocities within the transit left out; 2.45 errors and a Bayes factor of 20; Table 8 is what the rule below is scored against. An eccentricity is "unconstrained" there when its error is over 0.05.
- **Arras et al. 2012, arXiv:1107.6005**, Eq. 17, 23, 24: the tide that looks like an eccentricity.
- **Southworth, Wheatley and Sams 2007, arXiv:0704.1570**, Eq. 4: the gravity.
- **Householder and Weiss 2022, arXiv:2212.06966**: w of the star against w of the planet.
- **Gandolfi et al. 2017, arXiv:1706.02532**, Section 5.2: they gave each night's velocities an offset of their own for HD 3167 b, "particularly effective at filtering out the RV jitter". **The night term below is a milder form of it** (offsets with a common size that is fitted, in place of free ones). The exact form is Firefly's own and has no published support that we read.
- **Trifonov et al. 2020, arXiv:2001.05942**, Section 4.3: HARPS velocities before and after the fibre exchange at the end of May 2015 are two instruments.

No new paper was read for this ADR.

## Why the rule of ADR 0064 failed, and the new one
WASP-19 b was called eccentric at 4.6 errors and a ln evidence of 5.4. Its velocities were 62 in 23 nights of an active star, and the old noise model took them as 62 independent measurements. Velocities of one night share what the star and the instrument did that night, and a planet of 0.79 d shows only part of its orbit in a night, so the shared error passes for a shape of the orbit.

**The change is to the noise model, not to the thresholds:** the velocities of one instrument in one night share an offset, Gaussian about zero, of a size that is fitted with the jitter. It was developed on the 16 planets ADR 0064 had used up (`tune.py` in the run folder). There it lowers WASP-19 b's ln evidence from 3.6 to 1.1 with the same data and trend, and leaves HAT-P-2 b, HD 17156 b, HD 80606 b and WASP-8 b far above any threshold. All 16 then come out as published. **That is not evidence that it works, since it was made on them.** Its weakness on them: HAT-P-2 b's w is 191.5 +- 1.0 with the night term and 187.3 +- 0.8 without, against a published 187.0 +- 0.9, because an offset for each night leaves the slopes within a night fully trusted. The alternative tried before the scoring, letting a night's jitter count once however many velocities it has, was worse (WASP-19 b back at 4.6 errors and a ln evidence of 4.5) and was dropped.

### The rule (fixed before the scoring)
`e` is **judged** only if at least 30 velocities outside the transit, from at least 8 nights, are left, at most three other planets of the system matter, and each of those can be removed (decision 6). Then the orbit is

- **eccentric** if all three hold: `e` is at least 2.45 of its errors; the ln evidence, with the night term in the noise, favours it by 3.0 (= ln 20) or more; and it does not look like a tide, that is not (w within 30 degrees of 270 and e K under twice Arras et al.'s amplitude);
- **circular** if it is not eccentric and the 95% upper limit on `e` is under 0.1, or if it looks like a tide;
- **not determined** otherwise.

The thresholds are those of ADR 0064 but for two of our own with no published support: the 8 nights, and 0.1 for the limit.

## Acceptance test (written before the scoring)
**S. The rule, out of sample.** All planets with the flag E or C in Table 8 of Bonomo et al. that are not among the 16, and for which the function's own search finds velocities and `e` is judged. One run each through the package's code, seed 1. Known beforehand, from names, flags and counts only (no value was looked at): WASP-117 b, 38 b, 42 b, 89 b (E) and about 13 with C have 30 or more HARPS or HIRES velocities; what NASA's files add was not known.
- S1. No planet with the flag C is called eccentric.
- S2. At least 80% of those with the flag E are called eccentric, and none is called circular.
- S3. For those both call eccentric, `e` and w agree within 3 combined errors; K agrees within 3 combined errors for at least 90% of all that are judged.
- S4. At least 12 planets are judged, at least 3 of them with the flag E. With fewer the test decides nothing, which counts as not met.

**If S1, S2 or S4 is not met, the function gives no verdict on the eccentricity**: it prints K, the numbers and the conditions, and says that no rule is trusted. Nothing is changed after the scoring and scored again on the same planets.

**T. The code** (`tests/test_velocities.py`): the convention of w and the transit's true anomaly equal batman's; the marginal likelihood equals the one from the full covariance matrix; injected orbits are recovered; each trap of the research note has a test that fails when its guard is removed; a source that is down is a line and not a failure; a fit whose process is killed is a sentence and not a crash; the JSON holds no NaN.

**N. No harm.** No file of the transit fit is changed (`git diff` shows none of `prior_builder.py`, `config.py`, `retrieval.py`, `runner.py`), so no dry run is needed.

## Decisions
1. **A package `firefly/radial/`**: `sources.py` (where velocities come from), `orbit.py` (the fit), `velocities.py` (the function). Not `firefly/velocities/`, whose name the function takes.
2. **The fit runs in a process of its own**: `orbit.py` is started as a script and reads and writes a file. It imports nothing from Firefly, so a user's script needs no guard and a crash costs one line. A filler value had crashed scipy inside dynesty with a segmentation fault (ADR 0064).
3. **Everything linear is marginalised exactly**: K, offsets, trend, the other planets' circular orbits. Four to eight parameters are left to sample, and a fit takes about 10 s in place of 1 to 2 minutes for the prototype's form with the same noise model. K has a Gaussian prior 10 km/s wide about zero, so that a K that is not detected shows as one that is compatible with zero.
4. **Sources: the HARPS RVBank, HIRES (Butler et al. 2017) and NASA's files.** DACE answered 503 on every try on 2026-12-22, so no reader for it could be run, and one that was never run is not shipped. Each is a class with `find(star)`; one that fails is a printed line.
5. **One set for each instrument, the one with the most velocities**, and never two sets that hold the same observations (half or more of the smaller set's times within 0.01 d of the other's), whatever the instrument is called. HARPS is split at BJD 2457167 (the RVBank has no velocity between 2457163.9 and 2457170.5) and HIRES at 2453236.5 (19 August 2004, from the headers of NASA's files).
6. **Other planets of the system** whose K, expected from the archive's mass, the velocities could show are removed with circular orbits at the archive's period, with a second harmonic where the archive's `e` is over 0.1. One whose period is too uncertain for that is named, and `e` is then not judged.
7. **The trend** is of degree 0 when the velocities span under 5 periods, 1 under a year and 2 beyond. Fixed by the span and not by a test, so it is the same for the circular and the eccentric fit.
8. **Times.** Few sources say whether they are in UTC or TDB. The transit time's prior is therefore widened by 69 s, and a set in plain JD (no light-travel correction, up to 8.3 minutes) is left out when that could move a velocity by more than half its error. Day counts from 2440000 are recognised by their size; a time that is neither that, MJD nor a full Julian date is refused.
9. **The index of NASA's files** ships with the package: the star's name is only in each file's header, and the archive's bulk list has 1,071 files. It holds names, references, instruments and counts, no velocities.
10. **The gravity uses one paper's geometry**, a/R\*, Rp/R\* and i from the same row of NASA's table (its default row if that is complete, otherwise the newest that is; the first draft took the smallest error on a/R\*, which for HAT-P-2 b picked a paper with i = 90 and no error to speak of), and names it. The composite table is not used: its a/R\* comes from the star's mass and radius (ADR 0027), which is what this gravity is meant to avoid.

## Expected behaviour
A planet with no public velocities, or too few to fit, gets a sentence and `None`. Otherwise the console shows the sets used with their references, what was left out and why, the result, and where the files are: `firefly/velocities/<planet>/` with `velocities.csv`, `result.json` and a plot. Downloads are kept in `firefly/data/velocities/`.

## Result of test S (2026-12-22, one run each; `validation/velocities/score_2026-12-22.txt`)
The function's own search found velocities to fit for 61 planets with the flag E or C that the development had not used. For 42 of them `e` is not judged, nearly all for having under 30 velocities; 19 are judged.

- **S1: met.** None of the 14 judged planets with the flag C is called eccentric (7 circular, 7 not determined).
- **S2: met.** Of the 5 judged planets with the flag E, four are called eccentric (WASP-14 b, WASP-42 b, WASP-117 b, XO-3 b) and one is not determined (CoRoT-16 b, `e` 0.29 +- 0.14). That is exactly the 80% asked for.
- **S3: not met.** K agrees within 3 combined errors for 19 of 19 and w for all four, but **`e` of WASP-14 b is 0.0911 +- 0.0029 against 0.0782 +- 0.0013, 4.0 combined errors**. XO-3 b's is at 2.9.
- **S4: met.** 19 judged, 5 with the flag E.

By the rule written above, the verdict on the eccentricity is given, since S1, S2 and S4 are met. S3 failing says that **an error on `e` from this function can be too small**, and the guide says so.

**WASP-14 b is not explained.** Leaving out each of the four instruments in turn moves `e` only between 0.087 and 0.092, and without the night term it is 0.0914, so neither one bad set nor the noise model is the cause. Bonomo et al. had 12 HARPS-N velocities more and the times of secondary eclipses as a prior, neither of which the function has; whether that is the reason was not shown.

**The guard for the other star of a binary** (`targets_of`: HIRES has 55 Cnc B, 31 velocities, at the position of 55 Cnc) was in the code before the scoring (4392e1e). It acts on none of the 120 planets with the flag E or C that are in the archive, in either catalogue, so no result depends on it.

After the scoring two things were changed that touch neither the rule nor the fit: a draw of the star's mass cannot fall below 5% of its value (WASP-14's error took some below zero, which gave a NaN warning), and the wording of one line.

## Verification
- **T: met.** `tests/test_velocities.py`, 34 tests. 36 mutations (each guard, the convention of w, the night term, the rule's conditions, the process, the JSON) are all caught, after a control that passes.
- **N: met.** No file of the transit fit is changed.
- Independent numbers: Southworth et al.'s gravity of HD 209458 b (9.28 m/s²) and Arras et al.'s tide on WASP-18 (31.94 m/s; Eq. 17 gives 30.2) are reproduced from their own inputs; the 19 values of K above are published ones, though mostly from the same velocities.
- **Not verified:** a planet of a system with several others beyond HD 3167 (55 Cnc e's `e` is not judged); the stated error of the gravity; Windows. DACE has never been read.

## Terms of the sources
- **HARPS RVBank:** CC0 1.0 (the licence file of its repository). Its rows are a test fixture.
- **NASA Exoplanet Archive:** the pages read (acknowledgement, FAQ, contributed data) state no licence. They ask for a fixed sentence of acknowledgement, and, "if you use data from a specific literature reference, please acknowledge that reference directly". The shipped index holds file names, stars, instruments, references and counts and no velocities; four files are fixtures. `docs/citing.md` has the sentence, and each run names the papers.
- **VizieR (HIRES):** its licence page answered 404 on 2026-12-22 and 23, so nothing from it is in the repository; the test of its format uses made-up rows.

## What would make this wrong
- Activity that lasts longer than a night and is close to the planet's period: the night term does not model it.
- An outer planet that the archive does not list.
- Two sets of the same observations with different time corrections and few points.
