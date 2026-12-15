# 0025: ExoClock as the default source of P and t0, chosen planet by planet

- Status: Accepted 2026-12-15 (0.28.0). The refit below passed its pre-registered rule (as corrected). Originally Proposed (2026-12-12). The owner decided on 2026-12-11 that ExoClock is the default. **The forward test has run: rule 1 passed and rule 2 failed as written, but the owner decided on 2026-12-12 to keep a per-planet rule as a guard against either archive going stale. It is kept in a guarded form: ExoClock is the default and NASA is chosen only when the data say so** (results and the simulation below); implementation and the effect on fits are not done
- Date: 2026-12-12

## Feature
ADR 0021 (accepted) says ExoClock's ephemerides should replace NASA's period and mid-time where ExoClock has the
planet, chosen planet by planet by the owner's rule. ExoClock states **no licence** (checked 2026-12-10 and again
2026-12-11); the owner chose to rely on it anyway, and the output cites Kokori et al. This ADR fixes how the choice is
tested and made.

## Scientific basis
Kokori et al., ExoClock Project IV (arXiv:2511.14407, raw text read 2026-12-12): 620 updated ephemerides from about
30,000 measurements (ground, literature, Kepler, K2 and TESS), and, verbatim, **"All light-curves were acquired before
the end of 2023, and the literature mid-transit times were published by December 2023."** The live database
(`planets_json`, fetched 2026-12-12) has 776 planets, 620 of them with `ephem_parameters_ref = OSF.IO` (the catalogue of
that paper) and the rest with a literature reference; it has no per-planet date of last data. The paper gives no
reuse terms. Not read: its method sections in detail.

## Facts measured on 2026-12-12 (`validation/exoclock/`)
- 772 planets match by name between ExoClock and NASA `pscomppars`; 618 carry the ExoClock IV ephemeris.
- At a mid-2026 epoch the two predict mid-times more than 3 sigma apart for 116 planets (102 of them by more than 5
  minutes); XO-3 b is 888 minutes apart at 2446 sigma, because NASA's ephemeris for it is a 2025 paper about its changing
  period, so it is not a forward-test planet.
- **NASA's period and mid-time come from different papers for 126 of the 772 planets** (Kepler-1711 b: period 2022, t0 the
  KOI table), so the error formula sqrt(sigma_t0^2 + N^2 sigma_P^2) is optimistic for them (a covariance is missing).
- 16 planets have no NASA ephemeris error.
- Planets where both ephemerides predate 2024, with a TIC id and Tmag < 13: **471**, 76 of them in disagreement.
- The newest TESS sector on MAST (queried 2026-12-12) is 99 (5 January to 2 February 2026); sectors from 2024 on are
  therefore genuinely newer than ExoClock IV's data and than any NASA ephemeris published by 2023.

## Acceptance test (written before the work; nothing scored yet)
**Forward prediction.** For each of the 471 planets, every transit in a SPOC 120 s sector that starts on or after
2024-01-01 is timed with `fit_midtime` (shape from NASA's a/R\*, inclination and Rp/R\*, else ExoClock's), and each
source's predicted mid-time at that epoch is scored by (measured - predicted) / sqrt(measured error^2 + predicted
error^2). Four policies are scored **on the same transits**: always NASA, always ExoClock, the owner's per-planet rule
(smaller predicted-time uncertainty wins; beyond 3 sigma apart the one closer to the data ephemeris wins by a margin;
otherwise the more precise), and the data ephemeris alone. Planets with `ttv_flag` 1, resonant systems and
circumbinary planets are scored separately: no linear ephemeris predicts them, and **the default is decided on the
rest**.
1. **ExoClock becomes the default** only if on the planets where the two disagree its absolute residual is the smaller
   in at least 60% of them, and its residuals over their stated errors have a root-mean-square of at most 2 (otherwise
   its stated errors are inflated by the measured factor before rule 1 compares them).
2. **The per-planet rule is kept** only if its mean absolute residual (minutes) on the disagreeing planets is smaller
   than that of the better of the two fixed policies by more than the bootstrap standard error of the difference; else
   the better fixed policy is the default.
3. A planet with no NASA error uses ExoClock when it has the planet (rule 1 cannot be applied); with neither error the
   archive is used as now.
4. **The period is judged here, by this test, not by the scoreboard of ADR 0023**, whose period target is the median of
   published periods including discovery-era ones; ADR 0023's acceptance rule excludes the period for this change only.
5. Before any scoring, XO-3 b is checked by hand to show the method sees a stale ephemeris, not an artefact.
Wrong if the forward test cannot be run on at least 40 transits of at least 25 planets, or if neither source's errors
are within a factor 3 of the residuals.

## Second reading (2026-12-13; `docs/literature-notes-2026-12-13.md` on branch docs/literature-notes)
- **The x2.05 is corroborated:** ExoClock II says its new ephemerides "have an STD that is double what is expected from gaussian uncertainties" and that without scaling the uncertainties "would had been largely underestimated" (2110.13863, l. 85, 422); ExoClock III and IV scale by the residual RMS; Ivshina & Winn (2202.03401) add a per-system noise term and a 26 s floor and say "the uncertainties in some of the data points have been underestimated" (l. 420).
- **The papers compare ExoClock with the literature ephemerides, never with the NASA archive's default** ("more than 40% of the initial literature ephemerides had to be updated"); this ADR's NASA comparison has no published counterpart.
- **Not independent for pre-2024 TESS:** ExoClock IV fits TESS to the end of 2023 and says its own backtest after 2022 is optimistic because those data went into the catalogue (2511.14407, l. 1167). On a planet whose TESS data are all pre-2024 the guard barely tests anything, which fits all 14 scoreboard planets choosing ExoClock; the scoring of 2024 and later in the forward test is the independent part.
- ExoClock's own ephemerides use only individual mid-times and drop literature points with errors above 10 minutes (ExoClock II, IV).

## Decisions
- **ExoClock is the default for every planet it has, NASA the fallback, and a per-planet rule stays as a guard (the owner, 2026-12-12).** Rule 2 as pre-registered failed (the rule as first written, smaller stated error wins, was not better than always-ExoClock), but the owner's reason lies outside what the test could measure: archives may not be maintained, so either source could go stale. The rule is therefore kept in the **guarded form**: use ExoClock unless (a) the two sources disagree by more than 3 sigma, their stated errors inflated by the measured factors 2.05 (ExoClock) and 5.17 (NASA), **and** (b) the timings the data themselves give favour NASA by more than 3 standard errors of their mean offset. Where an uncertainty is used (the prior widths) it is inflated by the measured factor. The data ephemeris of ADR 0015 can still override either, as now. The forward test is to be re-run when TESS has added a year of sectors or an archive changes (`validation/exoclock/`, about 2 hours), and the default reconsidered if NASA overtakes ExoClock.
- The ExoClock JSON is cached like the other archives (same timeout and fallback) and a copy with its date is kept for
  every scored run; a fake keeps the unit tests offline.
- **Where it happens (corrected after review).** The default is set when the priors are built (`PriorBuilder`, through
  `firefly/ephemeris_source.py`), because `self.t0` and `self.P` also place the transits when the curves are cut. The
  guard runs later in `Retrieval.centre_ephemeris`, where the data's timings exist, and only changes the priors.
  **Limit:** the curves are cut around the default's transit times, so a badly stale ExoClock could leave the curves
  without the transit that NASA's time predicts; the guard then has nothing to time and keeps ExoClock (NASA has the same
  weakness today).
- **The period prior's width** is the chosen ExoClock error times 2.05 (at least 1e-7 d); the old widening to the gap
  between NASA's and the chosen period is not applied to ExoClock (it would undo the choice for the planets where the
  two disagree). NASA's own width is unchanged: its measured factor 5.17 is a separate behaviour change for planets ExoClock
  does not cover, to be scored on its own. The centre of the P prior is set with the choice (it was left at the archive's).
- **The data ephemeris still decides when it can:** it replaces the prior's centre when its period error is smaller than
  the (inflated) archive width, as in ADR 0015. ExoClock's smaller errors make the archive win that comparison more often;
  on the 43 forward-test planets with at least three sectors the data's own line and ExoClock were equal (3.1 and 4.05
  minutes, the data line closer on 53%), and most users have one or two sectors. The sampler fits P either way.
- **Decided by the owner (2026-12-12): option A**, today's comparison (the data replace the centre only when their period
  error is smaller than the archive's inflated width); option B (the data win whenever at least 3 epochs are timed) stays
  available as `ephemeris_source.DATA_PERIOD_RULE = 'always'` for the dry run to show.
- Interaction to log: the branch taken (which source, whether the data replaced it) is printed; HAT-P-26 b all missions
  is to be refitted, because its convergence has depended on the period prior (ADR 0014).
- `firefly(ephemeris_source=...)`: `'auto'` (default), `'exoclock'` (never switches) or `'nasa'` (the earlier behaviour);
  only for `archive='nasa'`, not for `fit_ttv` or edited priors.
- ExoClock also carries a/R\*, inclination and Rp/R\* with a literature reference (`transit_parameters_ref`): a source
  for the stage 2 priors (ADR 0026 onwards), not used here.

## Expected behaviour
Each run prints which source gave P and t0, citing Kokori et al., and, when both archives have the planet, whether they
agree at the data and which branch the guard took; NASA is the fallback when ExoClock has no entry or is unavailable.

## Verification
**The forward test (2026-12-12; scripts and output in `validation/exoclock/`, written before any scoring).** 11,928
transits predicted inside 668 SPOC 120 s sector files from 2024 on, timed with Firefly's `fit_midtime`; 4,341 transits of
339 planets could be timed (the rest had no data at the predicted time, no detectable transit, or sat at a sector edge).
Independent data: both ephemerides predate 2024 and the TESS data are newer than both. The scoring covers **318 planets
and 3,944 transits without the TTV flag**, far above the minimum fixed beforehand (25 planets, 40 transits).

| Policy (planets without the TTV flag) | Mean absolute residual per planet | Median |
|---|---|---|
| A: always NASA | 35.5 min | 7.3 min |
| B: always ExoClock | **6.9 min** | **1.7 min** |
| C: the owner's per-planet rule | 6.8 min | 1.7 min |
| D: the data's own line (only 43 planets have enough other sectors) | 3.1 min | 1.3 min |

- **Rule 1 passes.** On the 48 planets where the two sources disagree by more than 3 sigma at the transit, ExoClock is
  closer on **96%** (95% bootstrap interval 90% to 100%; the threshold was 60%). Mean absolute residual there: NASA
  106.7 min, ExoClock 27.6 min.
- **The ExoClock advantage is not confined to disagreements.** Over all 318 planets ExoClock is closer on 85% (269);
  on the 270 planets where the sources never disagree by more than 3 sigma it is still closer on 83% (3.2 min against
  22.9 min).
- **Error calibration: the second condition of rule 1 is missed narrowly.** The residuals over the stated errors have a
  root-mean-square of **2.05 for ExoClock (needed 2.0)** and **5.17 for NASA** (14.0 and 3.7 on the disagreeing
  transits). So ExoClock's stated errors are about twice too small and NASA's about five times, as the rule anticipated
  (the combined formula for NASA is optimistic where its period and t0 come from different papers: 126 planets). By the
  rule ExoClock's errors are inflated by 2.05 before use; the same is measured here for NASA (x5.2) for when it is the
  fallback. Within 1, 2 and 3 stated sigma: ExoClock 64%, 91%, 97%; NASA 48%, 76%, 87%.
- **Rule 2 fails as written.** The owner's per-planet rule scores 27.25 min against 27.59 min for always-ExoClock on the
  disagreeing planets: a difference of -0.34 +- 0.63 min (bootstrap), not larger than its error, so by the criterion
  fixed beforehand it earns nothing today. (The rule's second part, comparing with the data's own timings, needs other
  transits of the planet, which a user's fit often lacks.) The owner keeps a guarded form for a reason the criterion
  could not test (below).
- **The guarded rule** (`validation/exoclock/guarded_rule.py`, output saved beside it). On today's data it never picks NASA (0 of 4,341 transits), so it scores exactly as always-ExoClock: 6.86 minutes against 6.80 for the first rule (no difference), and on the TTV-flagged planets 17.2 minutes against 30.2 for the first rule, which was harmed. **Simulation of ExoClock going stale** on 25 planets where NASA happens to be good (< 3 minutes): when ExoClock is 15 minutes off the guard switches on 10% of their transits (14.9 to 13.7 minutes); at 40 minutes off, on 44% (40.1 to 22.5); at 120 minutes, on 83% (120.2 to 15.9). On the other planets it made **no false switch** (0.0% of their transits) in any of the three. Limits: the rule needs two or more other transits of the planet, so it cannot act on a single transit; it barely reacts to a 15 minute drift; and in the simulation NASA was chosen to be good, which a stale ExoClock does not guarantee. Cases where it would help in reality do not yet exist in the data.
- **TTV-flagged planets (21 planets, 397 transits), scored separately:** ExoClock still wins (17.2 min against 87.9 min),
  and the per-planet rule is worse than always-ExoClock (30.2 min).
- **Exceptions:** NASA is closer by more than 2 minutes on 8 of the 318 planets; the only large one is TOI-640 b (NASA
  0.9 min, ExoClock 29.3 min). The others are within a few minutes.
- **The code (2026-12-12):** `firefly/ephemeris_source.py`, the ExoClock download and cache in `archive.py`, the default in
  `PriorBuilder`, the guard and the period width in `Retrieval`. `tests/test_ephemeris_source.py` (26 tests) on real ExoClock
  and NASA entries and the real WASP-43 b TESS curves (one test makes ExoClock stale by 3 hours, a simulation, and the
  real curves pull the choice to NASA); 15 of 15 deliberate breakages caught. Parity and the full suite were not run (the
  baseline of ADR 0023 holds the machine).
- **Not yet done:** the effect on fits (the scoreboard planets whose priors change are
  re-run, ADR 0023's rule); using ExoClock's errors (inflated) for the prior widths; the 16 planets without a NASA error
  are handled by decision 3 (4 of them are in the scored set, 33 transits); a real fit of a planet whose period the
  catalogues disagree on (GJ 436 b's own run reported its data period 18 sigma from NASA's).

## Refit acceptance (pre-registered 2026-12-13, before any refit run)
The forward test above judges the source of P and t0. This judges what the change does to a fit. `validation/scoreboard/dry_run.py --compare` of the baseline against the ExoClock branch reports that **all 14 scoreboard planets' priors change**, so all 14 are refitted once under the baseline's settings (ADR 0023: nlive 800, 8 processes, TESS only; queue `scoreboard/exoclock_1213`, HAT-P-26 b first, because its convergence has depended on the period prior (ADR 0014), and WASP-18 b last, about 7.5 hours).

A planet **passes** if all of these hold:
1. It finishes with no traceback, and its log names the source of P and t0 (ExoClock, the NASA fallback, or the guard's branch).
2. For a/R*, inclination and Rp/R* (the period is left out for this change, as the rule of ADR 0023 says above), `validation/scoreboard/compare.py` of the new run against the baseline flags no value WORSE (moved away from its target by more than 1 sigma). A flagged value is not a failure when the baseline's own two runs of that planet differ by more than the move (the run-to-run scatter, ADR 0023); it is listed. WASP-18 b has one baseline run, so a flag there is a failure unless explained in the result.
3. The three planets whose baselines are not transits (55 Cnc e, KELT-11 b, WASP-127 b; b > 1 + k, ADR 0023) are run for completeness but are not counted for or against.

**Accepted for merge** (draft PR #42) if every counted planet passes. If a counted planet fails, its numbers are reported as they are and the owner decides; the change is not merged on a count. Two things this does not test, stated so they are not read into a pass: it is TESS only, so it says nothing about joint fits (HAT-P-26 b with all missions is refitted separately and judged by `fold_alignment.csv` and ADR 0014's checks), and it is one run per planet, so a difference smaller than the baseline scatter is not resolved.

**Erratum, 2026-12-14 (found while reading the first seven refits, before the verdict).** Criterion 2 above says a flagged value is excused when "the baseline's own two runs of that planet differ by more than the move", and that WASP-18 b alone has one baseline run. **That is wrong: the owner skipped the baseline's second passes on 2026-12-13, so every planet has exactly one baseline run and there is no measured scatter to excuse a flag.** The corrected rule, applied from here on: a flagged value is a failure unless the run-to-run scatter of that planet has been measured by a second run of the baseline code on it and the move is smaller than the two baseline runs' difference. HAT-P-26 b is the first planet flagged (a/R\* 12.46 +- 1.2 to 11.12 +- 1.3, 1.06 sigma worse, an error about the size of the move), so a second baseline-code run of it is queued after the refit (`scoreboard/scatter_1214`). The three planets without a transit in the baseline are still run but not counted.

## Result of the 14-planet refit (2026-12-14 and 15; one run each against the one-run baseline, the pre-registered rule above and its erratum)
`scoreboard/exoclock_1213` against `baseline_0221`, scored with `compare.py` (nlive 800, 8 processes, TESS only, the frozen snapshot): **all 14 finished with no traceback, and every log names ExoClock as the source of P and t0.** The three planets whose baselines are not transits (55 Cnc e, KELT-11 b, WASP-127 b) were run and are not counted; the 11 counted planets are:
| Planet | largest move of a/R\*, i, Rp/R\* (sigma, towards a flag positive) | flagged WORSE |
|---|---|---|
| WASP-39 b, GJ 436 b, KOI-94 d, Kepler-7 b, TrES-2 b, GJ 3470 b, TrES-3 b, WASP-43 b, WASP-4 b, WASP-18 b | 0.00 to 0.26 each; no flag | none |
| HAT-P-26 b | a/R\* 12.46 to 11.12 (+1.06 sigma worse; its error is 1.2) | a/R\*, **excused**: a second baseline-code run gave 10.90, so the baseline's own two runs differ by 1.56 and the ExoClock run (11.12, a move of 1.34) sits between them |
**By the rule, all 11 counted planets pass.** Not part of the rule and worth saying: HAT-P-26 b's period is 4.234501 with ExoClock against 4.234520 for the baseline (the paper's 4.234503 +- 0.000001); the uncounted planets moved as the earlier screening said (KELT-11 b a/R\* and Rp/R\* and WASP-127 b's inclination flagged, none with a transit in either run). WASP-43 b's a/R\* is still 3.1 sigma from the paper's 4.951 (ADR 0011), unchanged by this change. Not tested: joint fits (HAT-P-26 b with all missions is on the test campaign), a second run of every planet (so differences below the sampler's scatter are not resolved), and the unexplained fact that HAT-P-26 b's inclination came out 86.829 in both the second baseline run and the ExoClock run to three decimals (their a/R\* differ by 0.22), a coincidence or a pinned parameter that was not looked into.

**Checked afterwards (2026-12-15, code review of main).** (1) The excusal of HAT-P-26 b rests on identical inputs, and they were: the baseline run, the second baseline run and the ExoClock refit each log `MAST: 1 TESS light curve ... sector 50` and `Light curves: 3 generated, all used`, with 3 rows in `data_paths.csv`, so the 1.56 between the baseline's two runs is sampler scatter, not a change of data. (2) The sampler is unseeded: nothing in the installed TransitFit (`grep` for `seed`, `rstate`, `default_rng`, `RandomState` over every module) seeds dynesty, and Firefly's `seed` only seeds the choice of curves, so a second run measures scatter, as the campaign assumes. (3) The inclination coincidence is real and still unexplained. The folded inclinations are 86.82899 (second baseline run) and 86.82882 (ExoClock run), 1.6e-4 degrees apart with an error of 1.3, yet the runs are not duplicates: their unfolded-stage inclinations are 87.635 and 88.482, their asymmetric errors differ (-1.07/+1.92 against -0.95/+1.98), and so do a/R\* (10.90, 11.12), the argument of periastron (57 and 33 degrees) and the limb-darkening coefficients. The prior (Gaussian 88.6 +- 17.7) does not pin the value. By chance alone two agreeing to 1e-4 of the error would be rare; no cause was found, so treat HAT-P-26 b's inclination from these two runs as one unexplained coincidence, and look at it again on the second run of every planet in the test campaign (if a third run agrees to this precision there is a pinned parameter to find).

## What would make this wrong
- ExoClock's live values may include data after 2023 for the planets with a literature reference (not the 620); only the
  IV planets are used for the test.
- TESS timings of shallow transits are noisy; the test is only informative where the two predictions differ by more
  than a timing error.
- Both catalogues ingest literature mid-times, so they are not independent of each other, but TESS data from 2024 on
  are independent of both.

## Sources
Read: arXiv:2511.14407 (raw text, the passages named), the ExoClock `planets_json` file and NASA tables (2026-12-12),
MAST sector listings. Not read: the ExoClock methods in detail.
