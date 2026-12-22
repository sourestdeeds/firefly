# 0056: Find a star's JWST and HST data by its position, and by its name

- Status: Proposed
- Date: 2026-12-22

## Feature
JWST and HST observations are searched on MAST by the archive's name for the host with a wildcard (`WASP-39*`). MAST holds the name the observers wrote, so `HD-209458`, `GJ1214`, `HATP1` or `BD+01-316` (WASP-76) are not found, and `firefly('HD 209458 b', mission='jwst')`
says that there is no data. The same wildcard also matched other stars (fixed in 0.42.1). Kepler, K2 and CHEOPS are already searched by position.

## What was measured (2026-12-22, every public JWST stage-3 time series and every WFC3 G141 exposure on MAST against the hosts of the NASA archive)
- Within 2 arcminutes of an archive host: 194 JWST targets, of which the name search finds 103; 146 HST targets, of which it finds 65.
- The archive's positions are at epoch 2015.5. Moved by the proper motion to the date of the observation, 245 of 253 JWST target and host pairs within an arcminute are within 2 arcsec (176 without it; with epoch 2000 it gets worse). The others are other stars of a wide pair or offsets asked for by the observers.
- HST spatial scans are pointed off the star: WASP-6, WASP-12, WASP-62 and WASP-101 are 12 to 15 arcsec away although the target is the star, and one `WASP-19CEN` is 27.
- Real neighbours exist at such distances: `ADS 16402A` is 11 arcsec from HAT-P-1, and `WASP-94A` 15 arcsec from WASP-94 B, each a different star.

## Scientific basis
None is claimed: this is how two catalogues are matched. The epoch was found from the data above and agrees with the archive taking its positions from Gaia DR2; the archive's documentation was not read for this.

## Acceptance test (written before the code)
On the table above, kept as a fixture (target, position, date; `tests/fixtures/mast_targets/`):
1. **Nothing is lost:** every target that the name search of 0.44.0 finds is found.
2. **Most of the rest is found:** at least 95% of the JWST targets and 80% of the HST targets that are within 2 arcminutes of an archive host, leaving out those that belong to another star of a pair or to a companion (listed by name in the test).
3. **No target is given to two host stars** unless they are the two names of one system at under 5 arcsec. `ADS 16402A` is not HAT-P-1's, `WASP-94A` not WASP-94 B's, WASP-121 not WASP-12's.
4. **The fits so far see the same data:** for WASP-39 b and WASP-43 b the JWST observations and HST visits found live are those of 0.44.0, and the dry run of WASP-39 b with NIRISS is unchanged.
5. **Live:** HD 209458 b, HD 189733 b, GJ 1214 b, WASP-76 b and HAT-P-1 b now find data.
6. Mutations of the radius, the motion, the epoch and the name rule fail a test.

## Decisions
- **A target is the host's if it is within 10 arcsec of where the star was on that date, or within 60 arcsec with the host's name.** 10 is under the closest real neighbour seen (11.3) and over most pointing offsets; 60 holds the scans.
- **Names are compared without spaces, hyphens, underscores and case**, and a digit after the name still means another star.
- **The archive tables gain `sy_pmra` and `sy_pmdec`.** A table downloaded before has none until it is refreshed (7 days); the star is then taken as fixed, which finds 244 of the 253.
- **With no position in the archive** the search is by name, as before.
- **Not done:** Kepler, K2 and CHEOPS keep their own searches; Gaia is not asked for a better position.

## Expected behaviour
`mission='jwst'` and `mission='hst'` find data for more planets. The table of products shows each target as MAST names it. `hst_visits` can only name visits of the star.

## Verification
Criteria 1 to 3 against MAST's own table; no fit is run. **Not checked:** that every newly found product can be read and fitted. Several are of modes not tried before.

## What would make this wrong
A faint neighbour within 10 arcsec observed for its own sake would be taken for the host. None was seen in the table, which holds only stars someone has observed so far.
