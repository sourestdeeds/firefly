# 0094: Downloads are shared between run folders

- Status: Accepted
- Date: 2027-01-01

## Feature
The archive tables and the limb darkening files of LDTk (about 140 MB for one star) are kept in `firefly_runs/data/` of the folder a run is made from, and are downloaded again for every new folder. In a profile of a small fit of WASP-43 b in a new
folder, waiting on the network was about a quarter of the run. They are now also kept in one cache for the user, from which a new folder is filled.

## Scientific basis
None: where a file is kept.

## Acceptance test (written before the work)
1. A run of a planet in a new, empty folder, after one with the same cache, downloads no archive table and no limb darkening file.
2. What a fit is given is unchanged: `dry_run.py` differs from 0.76.0 in nothing but the folder of the limb darkening files.
3. A table in the run folder still comes first, and one which is too old is replaced as before; `FIREFLY_CACHE=off` gives the earlier behaviour.
4. The tests never read or write the user's cache, and the quick tests pass.

## Decisions
- **Where:** `~/Library/Caches/firefly` on macOS, `%LOCALAPPDATA%\firefly\Cache` on Windows, otherwise `$XDG_CACHE_HOME/firefly` or `~/.cache/firefly`. `FIREFLY_CACHE` names another folder, and `off` (or empty) turns it off.
- **Archive tables** are still read from the run folder, as tools and users expect. When one there is missing or too old, a fresh one is copied from the cache, and each download is copied to it. A copy keeps the file's modification time, by which its age is now judged.
- **Limb darkening files** are read from and written to the cache itself, as they do not change and are large. Those already in a run folder are left, and not used.
- **Not shared:** lightcurves, HST reductions and radial velocities, which stay with the run folder.

## Expected behaviour
The first fit from a new folder starts sooner. Deleting the cache only means that the files are downloaded again.

## Verification
By the criteria; the time saved on a new folder is measured and reported.

## Results (2027-01-01)
1. **Met.** With one cache, a small fit of WASP-43 b was run from a new folder and then from another. The first downloaded 207 limb darkening files (141 MB); the second none, and no archive table which the first had got (exoplanet.eu failed in the first, and so was fetched by the second). The runs took 207 and 95 s.
2. **Met.** `dry_run.py` for HAT-P-26 b and HD 3167 b differs from 0.76.0 only in the folder of the limb darkening files (and the run's own path).
3. **Met,** by tests in `tests/test_shared_cache.py`.
4. **Met.** `tests/conftest.py` turns the cache off; the user's cache did not exist after the tests. The full quick run had two failures (the variables to document, and the list of files in `utils/`), which were mended and their files run again; the Linux checks run them all.

## What would make this wrong
A download which was cut short and is kept: it would now reach every folder. The tables are checked and written whole; LDTk's files are cleaned by the check which was already there. Two fits writing one LDTk file at once could happen before, in one folder, and can still.
