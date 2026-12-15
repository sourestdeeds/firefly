# 0024: Eccentricity limits and errors from the archives, and exoplanets.org off by default

- Status: Accepted 2026-12-15 (0.27.0; steps 2 and 3 of ADR 0021) **with one stated gap**: the full suite passes (495 tests) and the code was exercised by the 14 TESS-only refits of ADR 0025, but those do not use the eccentricity rule, which only changes multi-mission fits; **a real multi-mission fit of a planet whose NASA eccentricity is an upper limit has not been run** (parity was dropped with the legacy code, PR #49)
- Date: 2026-12-11

## Feature
Three gaps in what Firefly reads (ADR 0021), all touching the eccentricity rule of ADR 0020 and the archive download:
1. NASA marks an eccentricity that is only an upper limit (`pl_orbeccenlim` = 1) or a lower limit (-1). Firefly did not
   download the flag, so these were fitted as measurements.
2. exoplanet.eu gives an eccentricity error for 2466 of its 3715 planets with an eccentricity; the loader dropped it, so
   `archive='eu'` never applied the rule.
3. exoplanets.org's file was last changed on 20 June 2019 and was still downloaded on every refresh.

## Scientific basis
The same as ADR 0020: an eccentricity that is not significantly above zero is not a detection (Lucy and Sweeney 1971, as
quoted by Bonomo et al., arXiv:1704.00373, Sec. 3; the threshold is `ECC_SIGNIFICANCE`). An upper limit says the
eccentricity is at most that value, which is the clearest non-detection. No paper was read for the choice of the error
side below; it is a choice (see Decisions).

## Facts measured on 2026-12-11 (NASA `pscomppars`, 5405 planets with an eccentricity)
- Flags: 5105 measured, **289 upper limits (288 with e > 0, none with an error)**, 11 lower limits. ADR 0020's "47
  upper limits" counted only those among the planets without an error.
- Of 2244 planets with e > 0, 1936 have both an upper and a lower error; 917 of those are asymmetric by more than 10%.
  Testing e against the error **toward zero** (the lower error) instead of the upper one (`pl_orbeccenerr1`, used so
  far) changes the verdict for 101 of the 1936, in both directions (1056 below the threshold with the upper error, 1035
  with the lower).
- exoplanet.eu: 2466 of 3715 planets with an eccentricity have both errors (1176 symmetric); none is negative.

## Acceptance test (written before the work)
1. A NASA row with `pl_orbeccenlim` = 1 (HAT-P-18 b: e = 0.03, no error, flagged as an upper limit) is fixed circular
   with a note saying why, with and without an error, and with `fit_eccentricity=True` it is kept.
2. A row with `pl_orbeccenlim` = -1 keeps its eccentricity free, with a note.
3. A cached NASA file **without** the column (every file cached before this change) behaves exactly as before and
   does not crash.
4. With the NASA error toward zero, a planet whose upper error is below the threshold but whose lower error is not is
   fitted; one whose lower error is above is fixed; with no lower error the upper error is used.
5. `archive='eu'` applies the test with exoplanet.eu's lower error (`eccentricity_error_min`); a planet without one
   stays free with the existing note.
6. `archive='org'` and `'all'` still work, and a refresh no longer downloads exoplanets.org unless one of them is asked
   for, when it warns that the file is frozen in 2019.
7. TESS-only behaviour and `priors()` by hand are unchanged except for these inputs (parity tests pass, with the
   archive-refresh difference listed in `tests/parity/README.md`).
Wrong if any of these fails, or if the default download still contains exoplanets.org.

## Decisions
- **Upper limit: not detected**, fixed circular, with the note "the archive gives e as an upper limit". **Lower limit:
  kept free** (a lower limit is evidence for an eccentricity), with a note. A missing column means no flag.
- **The error toward zero**, `pl_orbeccenerr2` for NASA (falling back to `pl_orbeccenerr1` if the column is absent or
  empty) and `eccentricity_error_min` for exoplanet.eu. This is a choice, not a published rule: it is the
  conservative one for the decision made here (it never fixes a planet circular that the data call eccentric with a
  smaller error). It changes the verdict for about 5% of planets with both errors, both ways.
- `ECC_ERROR_ARCHIVES` gains `'eu'`. `'org'`, `'all'` and `'spearnet'` stay out for the reasons in ADR 0020.
- exoplanets.org: left out of the refresh. `archive='org'` or `'all'` downloads it on demand and prints that its file
  was last changed on 20 June 2019. Rejected: removing the archive (a breaking change for callers). The closest-name
  search uses NASA names only (`search`), except `search_all`, which is used for `archive='all'`.

## Expected behaviour
A planet with an upper-limit eccentricity in a multi-mission fit is fitted circular and the run says so. Nothing else
changes for TESS-only fits. The first refresh after upgrading downloads the NASA table with the new columns.

## Verification
- `tests/test_eccentricity.py` and `tests/test_archive.py` (54 tests, no network): acceptance 1 to 6 on **real** NASA
  and exoplanet.eu rows (`tests/fixtures/README.md`), including a NASA file cached without the new columns. Eleven
  deliberate breakages of the code were all caught (one was missed at first and got its own test).
- The sign of the limit flag: NASA's column pages do not define it for eccentricity, and a documentation page for the
  older combined table defines the mass flags the other way round (+1 '>'). HAT-P-18 b settles it for flag 1: Bonomo et
  al. print "< 0.087" (raw text read) and NASA's Bonomo row is e = 0.087, no error, flag 1, so **1 is an upper limit**.
  The -1 flag (11 planets) is treated as a lower limit and left free; if it were an upper limit those 11 would stay
  free, which is the safe side.
- **Not yet run:** the parity tests and the full suite (the machine was busy with the baseline of ADR 0023), and a real
  multi-mission fit with an upper-limit planet.

## What would make this wrong
- A lower limit or an upper limit may be flagged inconsistently by NASA's curators; only the flag is used here.
- A real, poorly measured eccentricity with only an upper limit published would be fitted circular, as in ADR 0020.
- The error-side change was chosen on principle; its effect on fits was not scored (the scoreboard of ADR 0023 is
  TESS-only, where the rule does not apply).

## Sources
Read: NASA `pscomppars` (queried 2026-12-11), the cached exoplanet.eu file, ADR 0020 and ADR 0021. Papers: as ADR 0020.
