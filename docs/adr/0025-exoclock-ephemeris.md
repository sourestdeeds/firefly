# 0025: ExoClock as the default source of P and t0, chosen planet by planet

- Status: Proposed (2026-12-12). The owner decided on 2026-12-11 that ExoClock is the default; the forward test below decides how, and whether the choice rule is worth having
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

## Decisions
- ExoClock first, per the owner. Not decided yet: the choice rule and the margin in rule 2 (they follow from the test).
- The ExoClock JSON is cached like the other archives (same timeout and fallback) and a copy with its date is kept for
  every scored run; a fake keeps the unit tests offline.
- The choice is made in `Retrieval.centre_ephemeris`, where the data's epoch is known, not in `PriorBuilder`; both
  candidates and their sources are printed. Interaction to log: a narrow ExoClock period can beat the data ephemeris
  (`use_measured_ephemeris` adopts the data only when its error beats the archive's), so the branch taken is recorded
  before and after on the tuning planets.
- ExoClock also carries a/R\*, inclination and Rp/R\* with a literature reference (`transit_parameters_ref`): a source
  for the stage 2 priors (ADR 0026 onwards), not used here.

## Expected behaviour
Each run prints which source gave P and t0 and why, with both predictions; NASA is the fallback.

## Verification
Not started. The scripts for the candidate list are in `validation/exoclock/`.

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
