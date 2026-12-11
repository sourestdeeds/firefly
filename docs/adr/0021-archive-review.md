# 0021: Which exoplanet archives to read

- Status: **Accepted** (2026-12-11, the project owner: do all three steps below, make ExoClock the default for P and t0, choose it or NASA planet by planet, and go on to the stage 2 priors). Review only: the work has its own ADRs (0023 onwards)
- Date: 2026-12-10

## Feature
The owner asked whether other archives can sensibly be added. This is also a step towards the goal in
`CLAUDE.md`: priors that are right without the user touching them.

## What we read today, and what is wrong with it
Checked on 2026-12-10 against the files themselves.

| Source | Finding |
|---|---|
| NASA `pscomppars` (default) | Good and current. We do not fetch `pl_orbeccenlim`, so 47 planets whose eccentricity is an upper limit are fitted as if measured (ADR 0020) |
| exoplanet.eu | Its file has `eccentricity_error_min` and `_max` (2467 planets); our loader drops them. The download is slow (about 7 KB/s) and timed out again today |
| exoplanets.org | **The file we download was last changed on 20 June 2019** (HTTP `Last-Modified`). It has eccentricity error and limit columns that our loader drops |
| Open Exoplanet Catalogue | No eccentricity errors in the table we read. How current it is was not checked |
| SPEARNET tables | Firefly's own transit fits, appended by each TESS run: useful as a record, not an independent source |
| NASA `k2pandc` | Downloaded, never read |

## Candidates

| Source | What it would add | Reachable | Terms |
|---|---|---|---|
| **ExoClock** (`/database/planets_json`; Kokori et al., arXiv:2511.14407) | Ephemerides refit from many mid-times, 776 planets | yes | **No licence or citation instruction found** on the home, publications or planets pages |
| SWEET-Cat | Homogeneous host-star parameters (4369 rows; file changed 1 October 2025), the input a stellar-density prior on a/R\* would need | yes | not checked |
| TEPCat | Homogeneous transiting-planet parameters | **no**: the host refused or timed out from this machine | not read (a search summary says free with citation; unverified) |

### ExoClock against NASA
772 of its 776 planets match a NASA row by name; 762 have a period error in both.

- Its period error is smaller in 69% of them, **more than ten times smaller in 25%**; the median ratio is 2.8.
- The two periods differ by more than 3 combined sigma for **111 planets (15%)**, 22 by more than 10. Which is
  right in those cases was not checked.
- Against the published values we hold, on our three benchmark planets:

  | Planet | Paper (register) | NASA | ExoClock |
  |---|---|---|---|
  | HAT-P-26 b | 4.234503 +- 1e-6 | 4.23452 +- 1.5e-5 | 4.2345013 +- 3.2e-7 |
  | WASP-43 b | 0.81347406 +- 1e-8 | 0.813475 +- 1e-6 | 0.813474057 +- 1.4e-8 |
  | WASP-39 b | 4.0552842 +- 3.5e-6 | 4.0552941 +- 3.4e-6 | 4.05528028 +- 1.4e-7 |

  ExoClock is closer in all three. **These are not fully independent**: ExoClock uses literature mid-times, which
  may include these papers' data. Three planets.

Its other parameters (a/R\*, i, Rp/R\*, e) are not new information: for HAT-P-26 b they are Hartman et al.'s,
as in NASA.

This matters because the period prior has caused real failures: the joint HAT-P-26 b fit fails with the NASA
period and converges with one measured from the data (ADR 0014, runs A and B, two each).

## Decisions (the owner's, 2026-12-11) and the order of work
The order was set with the advisor: a baseline score is recorded **before** anything changes a prior, because
afterwards the old defaults can no longer be measured.

0. This ADR accepted (done).
1. **Held-out set and scoreboard first (roadmap stage 1; ADR 0023).** About 10 planets chosen and dated before any
   fit, a one-command scoreboard, the baseline run on `main` at 0.22.1 (two runs per planet, one at a time).
2. **Fix what we already read (ADR 0024).** Fetch `pl_orbeccenlim` and treat an upper limit as not detected (a lower limit,
   2 planets, stays free); a cached file without the column means "no flag", never a crash. Keep exoplanet.eu's
   eccentricity errors; they are asymmetric, so the 2.45 sigma test of ADR 0020 uses the error towards zero, and
   the ADR says so. This touches multi-mission eccentricity only, so it can merge while the baseline runs.
3. **Stop using exoplanets.org by default (ADR 0024).** Removing `archive='org'` would break callers: keep it working with a
   printed warning that its file was last changed on 20 June 2019. First check whether the closest-name matching
   draws on its names; if so, target resolution changes and the parity difference is recorded.
4. **ExoClock is the default source of P and t0 where it has the planet, chosen planet by planet** (ADR 0025):
   (1) the source whose predicted-transit-time uncertainty sqrt(sigma_t0^2 + N^2 sigma_P^2) at the epoch of the
   data is smaller wins; (2) if they disagree by more than 3 sigma, the one closer to the mid-times measured from
   the user's own curves wins (the data ephemeris, ADR 0015), the gap having to clear 3 sigma by a margin because
   those errors are known to be up to 2.5 times too small; (3) if they agree, the more precise. Both candidates are
   carried with their provenance and both printed. Details that must be settled first: the choice belongs in
   `Retrieval.centre_ephemeris`, where the data's epoch is known, not in `PriorBuilder`; NASA's `pscomppars`
   period and t0 can come from different papers (check the reference columns), which makes its uncertainty
   formula optimistic; and a narrow ExoClock prior can beat the data ephemeris (`use_measured_ephemeris` takes the
   data only when its error is smaller than the archive's), so the branch taken must be logged before and after on
   every tuning planet. The ExoClock JSON is cached with the other archives' timeout and fallback, a fake keeps the
   tests offline, and Kokori et al. are cited in the output. **ExoClock states no licence** (checked 2026-12-10;
   the Haiku search of 2026-12-11 found none either): the owner chose to rely on it anyway, so that is recorded here.
5. **Stage 2 priors (ADR 0026 onwards), one ADR each, worst first.** No paper found gives a numeric width for a prior
   on a/R*, inclination or limb darkening, so the widths come from a measured population rule: the scatter between
   independent solutions of the same planet in the NASA `ps` table, which gives an empirical floor for a/R*, i and
   P. Inclination is bounded by geometry (b <= 1 + Rp/R*, so cos i >= (1 + k)/(a/R*), and 90 degrees). A prior on
   a/R* from stellar density is the riskiest (HAT-P-26 b's archive values give 11.74 against the published 12.51
   +- 0.07, and archive host masses and radii are often themselves transit-derived, which makes the prior circular):
   it uses only host parameters of independent provenance (SWEET-Cat, columns and terms still to be read), keeps the
   width honest about the radius error, and HAT-P-26 b is an explicit acceptance case. Then limb darkening for TESS
   and ground, host-star errors and the P/t0 error calibration. TEPCat is retried from another network.
6. Then Kepler, K2 and CHEOPS.

**Gates for every step:** one ADR with acceptance criteria written first, a real-data test, a mutation check, a
parity note wherever the TESS path changes, a version bump, and acceptance only if the tuning set improves and no
held-out planet gets worse against the baseline of step 1.

## Acceptance test for decision 4 (written before the work)
Before it becomes a default: on the tuning planets, priors from ExoClock give a period within 3 sigma of the
data ephemeris, and no fit gets worse. Against published ephemerides is **not** independent (both catalogues
ingest literature mid-times), so the test is forward prediction: for the planets where the two sources differ by
more than 3 sigma and that have TESS sectors newer than the data in Kokori et al. (2025), time those transits with
`fit_midtime` and score each source's residual divided by its own stated uncertainty. That tests accuracy and the
honesty of the errors, for at least 10 planets. Wrong if NASA is closer in most of them, or if either source's
residuals are not roughly unit-scaled; then ExoClock is not made the default and the owner is told.

## Sources
- Read: the catalogue files and HTTP headers named above, and ExoClock's home, publications and (in part)
  planets pages.
- Not read: Kokori et al. (arXiv:2511.14407; id, title and first author checked against the arXiv API only).

## What would make this wrong
The sample check in the acceptance test; and a licence that does not allow reuse, which would rule out
decision 2 however good the numbers are.
