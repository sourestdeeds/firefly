# 0023: The scoreboard and the held-out planets

- Status: Accepted (2026-12-11), the held-out list is **fixed by this ADR and is not to be changed after any fit**
- Date: 2026-12-11

## Feature
Roadmap stage 1 and the first step of ADR 0021: a fixed set of planets, fitted with nothing hand-edited, scored
against published values, so that every later change to a prior or an archive can be judged against what the old
defaults scored. Without a baseline recorded first, a before-and-after is impossible once priors change.

## Scientific basis
No paper gives this; it is the evaluation discipline of `docs/roadmap.md` ("Rules that keep it honest"). The
published values to compare with are read from the raw text of each planet's paper into the reference register
(`docs/reference-values.csv`), as for the tuning set. The NASA table is not ground truth (`CLAUDE.md`).

## The planets
**Tuning set** (these have shaped the code): WASP-39 b, WASP-43 b, HAT-P-26 b. Also excluded from the held-out
choice because tests were written on them: HAT-P-17 b and HAT-P-18 b (ADR 0020).

**Held-out set**, chosen by rule from NASA's `pscomppars` and `ps` tables (queried 2026-12-11) by
`validation/scoreboard/choose_heldout.py`, **before Firefly was run on any of them**. Each category's pool is
filtered as below, ranked by the number of published solutions of a/R\* or inclination in the `ps` table (so that
published values exist to compare with; ties by name), and the top planet that has TESS time-series products from at
least two sectors on MAST (queried the same day) is taken.

| Category | Pool filter (all also: TIC id, Tmag <= 13.5, at least 3 published solutions) | Chosen | TESS sectors |
|---|---|---|---|
| A quiet hot Jupiter | ttv_flag 0, P 1 to 6 d, R > 0.8 R_J, Tmag <= 11 | **TrES-2 b** | 14, 26, 40, 41, 54, 55, 74, 75, 80, 81, 82 |
| B detected eccentricity | e > 0.1, e/error > 10, no limit flag, Tmag <= 12 | **GJ 436 b** | 14, 22, 49 |
| C grazing | b + Rp/R\* > 1, Tmag <= 12.5 | **TrES-3 b** | 14, 25, 26, 40, 52, 53, 79, 80 |
| D faint host | 12 < Tmag <= 13.5, R > 0.8 R_J | **Kepler-7 b** | 14, 40, 41, 54, 55, 74, 75, 80, 81 |
| E long period | P > 10 d, R > 0.8 R_J, Tmag <= 12 | **KOI-94 d** | 14, 15, 41, 54, 55, 74, 75, 81, 82 |
| F small planet | R < 4 R_Earth, Tmag <= 10, P < 15 d | **55 Cnc e** | 1, 2, 21, 42, 44, 46, 72 |
| G M-dwarf host | Teff < 3900 K, Tmag <= 13 | **GJ 3470 b** | 2, 42, 44, 45, 46, 71, 72 |
| H ultra-short period | P < 1 d, R > 0.8 R_J, Tmag <= 12 | **WASP-18 b** | 1, 2, 3, 29, 30, 69, 96 |
| I puffy giant | R > 1.2 R_J, M < 0.4 M_J, Tmag <= 12 | **KELT-11 b** | 1, 9, 62, 89 |
| J TTV flag set | ttv_flag 1, Tmag <= 12.5 | **WASP-4 b** | 1, 2, 28, 29, 69, 96 |
| K independent ground data | added by hand: its six ground curves are in the tests (`tests/test_wasp127b.py`) | **WASP-127 b** | (TESS) |

Eleven planets. The rule gave GJ 3470 b for G (GJ 1214 b ranks higher but has fewer than two TESS sectors) and
KELT-11 b for I (WASP-127 b is second there). The sector lists are those of all TESS time-series products on MAST; whether
every one is SPOC 120 s is not checked, and a planet Firefly cannot fit counts as a failure in the score, not as a
reason to swap it. Some choices are hard on purpose (Kepler-7 b and KOI-94 d are faint Kepler-field stars, 55 Cnc e
is very bright and TESS data of long-period KOI-94 d show few transits per sector).

## What is recorded for every planet
- **What "published" means here, a weaker standard than for the tuning set.** Reading eleven papers' raw text first
  would delay the baseline, so the target is the **consensus of the published solutions in NASA's `ps` table**
  (`validation/scoreboard/consensus.py`, output `consensus_2026-12-11.csv`: for each of a/R\*, i, Rp/R\* and P the number
  of solutions, the median, the spread (1.4826 x MAD) and the range). These are NASA's listing of each paper's
  numbers, **not re-read from the papers**. The consensus spread is sometimes tiny from few solutions, so the
  uncertainty used for scoring is the largest of the spread, a quarter of the range and 0.5% of the median
  (a stated choice with no published basis), added in quadrature to the fit's error. Where the median is doubtful
  (HAT-P-26 b's four NASA solutions have median a/R\* 13.07 against the paper's 12.51 +- 0.07) the tuning set keeps the
  raw-text paper values already in the register. A paper is read into the register when its planet's consensus is
  wide or a score depends on it.
- **Settings.** Firefly's defaults are `nlive=2000` on one process, which takes hours per planet; the scoreboard uses
  `firefly('<planet name>', nlive=800, nprocs=8)` and **every other argument at its default**, so it measures the
  data and prior choices with the sampler held fixed (800 converged in the variance study). Whether a user's
  default of 2000 should change is a separate question.
- Firefly at the commit under test (0.22.1: `main` at 460bff3 with the TransitFit fork), at least two runs, one at a
  time, with the archive tables as cached on 2026-12-10. For each of a/R\*, i, Rp/R\* and P: the distance from the
  published value in combined sigma, the scatter between runs over the reported error, and every check the run
  printed (batches, fold alignment, jitter at a limit, which ephemeris branch ran, which source gave P and t0).
- Compute: **measured, not the 45 minutes first assumed.** Cost follows the number of TESS curves (batches): TrES-2 b (95
  curves) 2.2 h, GJ 436 b 0.8 h, TrES-3 b 2.6 h, Kepler-7 b 2.3 h, KOI-94 d 1.4 h, 55 Cnc e 0.5 h, GJ 3470 b 2.2 h,
  WASP-18 b (224 curves) several hours. The first pass over the 14 planets takes about 25 hours, the baseline about 50.
  **WASP-18 b run 2 is skipped** (the owner, 2026-12-12): one run takes about 7.5 hours (74 batches), so the scatter between runs
  is not measured for that planet; its single run is still scored against the targets. It stays in the list as a held-out planet.

## Acceptance rule for every later change (written before any is made)
A change is **accepted** only if (a) on the tuning set no parameter's mean distance from the published value gets
worse by more than the baseline's run-to-run scatter and the sum of distances improves, and (b) on the held-out set
no planet gets worse in any parameter by more than one combined sigma **and** more than the baseline's scatter,
and no planet that was fitted before now fails. The held-out list is never changed, added to or removed from after
a fit; a planet that cannot be fitted stays in the list as a failure. If a change is wrong it is reverted, not the list.

## Revision of 2026-12-12 (made after the first seven results were read, before any prior was changed)
The period target used the same floor as the others, 0.5% of the median, which is about 0.01 d: every period distance
was 0.0 whatever the fit gave, so a period could never fail. For the period the uncertainty of the target is now the
spread of the published periods or 1e-6 of the median, whichever is larger. The scoring script also no longer counts the
dynesty slice-option notice, printed by every run, as something the run reported. The planet list and the other three
parameters' targets are unchanged. With the revised period target the first seven runs are 0.0 to 0.8 sigma on it.

## Expected behaviour
One command writes a table per commit; it runs unattended; a failed fit is a row, not a crash.

## Verification
Baseline runs started 2026-12-11 (`~/DEV/firefly-runs/scoreboard/baseline_0221/`, two passes over the 14 planets, held-out
first). Its results and the scoring script are added here when the runs are read.

## What would make this wrong
- The category pools were set by the author, and "ranked by published solutions" favours well-studied planets, so
  the set is not a random sample of planets.
- Published values are model dependent (WASP-127 b's own paper gives two inclinations 3 degrees apart), so a distance
  in sigma is not a verdict.
- Eleven planets at two runs each say little about a rare failure, and a single baseline cannot show a small change.

## Sources
Read: NASA Exoplanet Archive `pscomppars` and `ps` tables, MAST holdings (both queried 2026-12-11). Papers: none yet.
