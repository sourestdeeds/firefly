---
name: firefly-astropy
description: Use when writing or debugging code in Firefly that touches astropy, astroquery or a telescope's files - a time that is off by seconds, minutes or a constant (BJD_TDB, UTC, TT, BKJD, BTJD, MJD), sky positions and proper motion, a MAST or DACE query, FITS or ECSV columns, quality flags, big or remote files, units and constants, astropy warnings. Not for adding a whole data source (firefly-data-pipeline) or for what the numbers mean (transit-astrophysics).
---

# astropy and astroquery as Firefly uses them

Checked 2026-12-22 with astropy 8.0.3, astroquery 0.4.12, numpy 2.4.6 and pandas 3.1.2; every snippet was run. `lightkurve`, `fsspec`
and `s3fs` are **not** installed and nothing here needs them (ADR 0054 rejected lightkurve). In the snippets `FIX` is `<repo>/tests/fixtures`.

## Times: everything a fit sees is BJD, about 2.46e6

| Source | In the file | To BJD | Scale |
|---|---|---|---|
| TESS (`tess.py`) | `TIME` = BJD - 2457000 | `+ 2457000`, a constant in `_save` | TDB |
| Kepler, K2 (`kepler.py`) | `TIME` = BJD - 2454833 | `+ BJDREFI + BJDREFF` **read from the header**; no header value is an error | TDB |
| JWST `_whtlt.ecsv` (`jwst.py`) | `BJD_TDB` is MJD-style in spite of its name | `+ 2400000.5` | TDB; `MJD_UTC` beside it is not used |
| CHEOPS (`cheops.py`) | `BJD_TIME`, full | none | **TT**; anything else is refused |
| HST | headers `EXPSTART`, `EXPEND` are MJD in UTC at the telescope; Iraclis writes `bjd_tdb_array` | none | TDB, middle of the exposure |
| The user's curves (`external.py`) | what `time_offset` says | only `BJD_TDB` is accepted, and times outside 2.3e6 to 2.5e6 are refused | TDB |

Recognise a wrong time by its size:

- **0.5 d**: MJD against JD.
- **69.18 s**: UTC taken for TDB (any date since 2017).
- **up to 8.3 min, changing through the year**: no light-travel correction (JD taken for BJD).
- **half an exposure** (51.6 s for the WFC3 visit of `tests/test_real_data.py`): start for middle.
- **under 2 ms**: TT for TDB. Leave it.

UTC at the telescope to BJD_TDB, the conversion that test uses to check Iraclis (agreement 0.00 s over 75 exposures):

```python
import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

h = pd.read_csv(FIX / 'wfc3_visit' / 'wasp43b_iccz30_headers.csv')
star = SkyCoord(h.RA_TARG[0] * u.deg, h.DEC_TARG[0] * u.deg)
centre = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)           # good to 23 ms for low orbit; an observatory's own site on the ground
t = Time(((h.EXPSTART + h.EXPEND) / 2).to_numpy(), format='mjd', scale='utc', location=centre)
bjd = t.tdb.jd + t.light_travel_time(star, kind='barycentric', ephemeris='builtin').to_value(u.d)
iraclis = np.sort(pd.read_csv(FIX / 'wfc3_visit' / 'wasp43b_iccz30_white.csv').Time)
assert abs(bjd - iraclis).max() * 86400 < 1
```

`location` must be on the `Time`, or `light_travel_time` raises. `'builtin'` needs no download. Never correct TESS, Kepler, JWST or CHEOPS
times: they are barycentric already. **JWST is at L2**, about 5 s of light away, so the geocentre is wrong for its `MJD_UTC`.

## Positions: the archive's epoch is 2015.5

ADR 0056 measured it: with the proper motion applied from 2015.5, 245 of 253 JWST targets are within 2 arcsec of their star (176 without). Use
`firefly/missions/targets.py`; do not write another match. `Star.separation` is flat-sky and equals astropy's to 0.01 mas for GJ 1214, which moved 6.7 arcsec by 2022:

```python
import warnings
from firefly.missions.targets import Star

g = pd.read_csv(FIX / 'mast_targets' / 'hosts.csv').set_index('host').loc['GJ 1214']
star = Star('GJ 1214', g.ra, g.dec, g.sy_pmra, g.sy_pmdec)                   # pmra has the cos(dec) in it
then = SkyCoord(g.ra * u.deg, g.dec * u.deg, pm_ra_cosdec=g.sy_pmra * u.mas / u.yr,
                pm_dec=g.sy_pmdec * u.mas / u.yr, obstime=Time(2015.5, format='jyear'))
with warnings.catch_warnings():
    warnings.simplefilter('ignore')                                         # ERFA "distance overridden": no parallax was given
    now = then.apply_space_motion(new_obstime=Time(59780., format='mjd'))
assert star.separation(now.ra.deg, now.dec.deg, 59780.) < 1e-4
assert 6 < then.separation(now).arcsec < 7
```

`star.owns(table)` takes a row within 10 arcsec, or within 60 with the host's name: HST scans point 12 to 27 arcsec off, and HAT-P-1 has a
real neighbour at 11. Kepler, K2 and CHEOPS keep their own cones and take the nearest target. DACE's positions are not at the archive's epoch (GJ 436 is
18.7 arcsec away, `cheops.py`), which is why its cone is 60 arcsec. A cached table older than 0.45.0 has no `sy_pmra`.

## MAST

```python
from astroquery.mast import Observations as obs
from firefly.missions.targets import observations_of

found = observations_of(star, obs.query_criteria, obs_collection='JWST', dataproduct_type='timeseries', calib_level=3)
assert len(found) >= 3 and not len(obs.query_criteria(obs_collection='JWST', calib_level=3, target_name='GJ 1214*'))
```

- **Never search by name alone.** MAST has the observers' spelling (`GJ1214`), and `WASP-12*` also matched WASP-121 and WASP-127.
- `query_criteria` takes `coordinates` and `radius` as text with units and ANDs the rest. `t_exptime=120` finds TESS 120 s data; `s_ra` and `t_min` can be missing.
- TESS rows include `_dvt.fits` (data validation, not a light curve): `_search` drops them, and rows can then be zero although the query was not.
- `t_obs_release` (MJD) after now means proprietary. `get_product_list` of one JWST observation gave 829 rows: filter on the end of
  `productFilename`, `_whtlt.ecsv`, with the observation's own name in front, since every segment has files too.
- MAST answers HTTP 500 at times: five attempts, `sleep(5 * (attempt + 1))`, then raise the last error. One query at a time; no
  published rate limit was read. DACE's client sets no timeout (`cheops.deadline`).
- Downloads: `Table.read(url)` verifies against certifi only, so `_read` falls back to `requests`. Never switch verification off.

## Files

```python
import io
from astropy.io import fits

blob = (FIX / 'kepler' / 'kepler7_q2_llc.fits').read_bytes()                 # or requests.get(url, timeout=(10, 600)).content
with fits.open(io.BytesIO(blob)) as hdul:                                    # nothing written to disk
    head, data = hdul[1].header, hdul[1].data
    time = np.asarray(data['TIME'], float) + head['BJDREFI'] + head['BJDREFF']
```

- **FITS columns are big-endian.** `DataFrame({'t': data['TIME']})` is built, then fails at the first filter or sort ("Big-endian buffer not
  supported"). `np.asarray(column, float)`, or `Table.to_pandas()`, first.
- **Part of a remote file.** MAST answers a `Range` request (206), so a header costs 29 kB of a 1.18 GB `x1dints`. Without `fsspec`,
  `fits.open(url, use_fsspec=True)` cannot be used; do it by hand, and check for 206 or the whole file comes:

```python
import requests

url = 'https://mast.stsci.edu/api/v0.1/Download/file/'
uri = 'mast:JWST/product/jw01803-o001_t001_miri_p750l-slitlessprism_x1dints.fits'
r = requests.get(url, params={'uri': uri}, headers={'Range': 'bytes=0-28799'}, timeout=60, stream=True)
assert r.status_code == 206
block = r.raw.read(28800)
assert fits.Header.fromstring(block[:block.find(b'END' + b' ' * 77) + 80])['NINTS'] == 4320
```

- `Table.read(path)` for ECSV and `format='ascii.mrt'` for journal tables. ECSV reads can be masked: `np.asarray(col, float)` before arithmetic.

## Which points are kept

| Mission | Rule |
|---|---|
| TESS | `QUALITY & mask == 0`, a **bit field**: 36 is 4 + 32. Comparing values for equality was a bug here |
| Kepler, K2 | `SAP_QUALITY == 0`, stricter than TESS |
| CHEOPS | `EVENT` is **decimal digits**, not bits: `event_ok` with the pycheops limits |
| JWST | no flags and no errors in `_whtlt`: the error is one number from the scatter; median not above 0 or scatter over 5% is refused |
| HST | none; first orbit and first exposure of each orbit dropped (ADR 0011) |

## Units and constants

`firefly/utils/constants.py` (metres) equals astropy's `au`, `R_sun` and `R_jup` exactly: import from there, and never type a ratio again. TransitFit's `a` is in AU, its
`t14` in minutes, `density_scatter`'s cadence in seconds, wavelengths in nm.

## Warnings

Harmless: `UnitsWarning` for `e-/s`, `BJD - 2454833`, `electrons` and `TIMESYS=UTC` (mission files ignore the FITS unit standard), and ERFA's "distance overridden". **Not harmless:** ERFA
"dubious year", which says that an offset was added twice or not at all (only `scale='utc'` warns; `'tdb'` stays silent). `quiet_known_warnings` hides three (pandas and dynesty) and no astropy one: silence at the call, never globally.
