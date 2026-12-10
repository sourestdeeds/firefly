# 0021: Which exoplanet archives to read

- Status: Proposed (review only, no code; adding or removing a source changes priors for many planets, so it is the project owner's decision)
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

## Decisions (proposed, in order)
1. **Fix what we already read**: fetch `pl_orbeccenlim` and treat an upper limit as not detected; keep
   exoplanet.eu's eccentricity errors. Small, and it completes ADR 0020.
2. **ExoClock for P and t0 only**, as the prior centre where it has the planet, with the data ephemeris
   (ADR 0015) still able to override it. **Ask ExoClock about reuse terms first.**
3. **Retire exoplanets.org**, or keep it only for `archive='org'` with a warning that it is frozen in 2019.
4. **SWEET-Cat** when the a/R\* prior is worked on (roadmap, stage 2).
5. TEPCat: try again from another network.

## Acceptance test for decision 2 (written before the work)
Before it becomes a default: on the tuning planets, priors from ExoClock give a period within 3 sigma of the
data ephemeris, and no fit gets worse; and the 111 disagreeing planets are sampled (at least 10) against their
published ephemerides to see which source is right more often. Wrong if NASA is right in most of them.

## Sources
- Read: the catalogue files and HTTP headers named above, and ExoClock's home, publications and (in part)
  planets pages.
- Not read: Kokori et al. (arXiv:2511.14407; id, title and first author checked against the arXiv API only).

## What would make this wrong
The sample check in the acceptance test; and a licence that does not allow reuse, which would rule out
decision 2 however good the numbers are.
