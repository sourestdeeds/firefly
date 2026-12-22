# Hubble WFC3

HST WFC3/IR spatial-scan curves carry a ramp in every orbit, a slower trend over the visit and a small offset between
forward and reverse scans. `mission='hst'` finds a planet's G141 transit visits on MAST (by the position of its star, and by its name), downloads them, reduces them
with [Iraclis](https://github.com/ucl-exoplanets/Iraclis) (a dependency, run in your Python process) and fits them with
the model of the TransitFit paper (Hayes et al., arXiv:2103.12139, Sec. 3.4, Eq. 29). Following the paper, the first
orbit of each visit and the first exposure of each later orbit are dropped ([ADR 0032](../adr/0032-hst-as-a-mission.md)).

```python
from firefly import firefly

firefly('wasp43b', mission='hst', hst_visits=['iccz30', 'iccz31', 'iccz32'], nlive=800)
```

Real output of that call, on a second run when the visits were already reduced:

```
WASP-43 b: 3 G141 visits: iccz30, iccz31, iccz32
  left out iccz34: no whole transit after the first orbit
  left out iccz35: no whole transit after the first orbit
  left out iccz37: fewer than two orbits
  ...
iccz30: already reduced
iccz31: already reduced
iccz32: already reduced
HST curves: 3 WFC3 G141 visits, 162 points.
  iccz30: 4 orbits, 54 points (21 dropped: the first orbit and the first
exposure of each other), scatter 3.36e-03
  ...
Light curves: 3 in 1 filter.
  HST WFC3 G141 (1100-1650 nm)   3 curves     162 points

Ephemeris priors: P sigma 1.00e-06 d (archive uncertainty); t0 moved 1331 epochs from 2455528.8677 to 2456611.6030 to sit on the data.
No data ephemeris (0 of 3 curves could be timed): 0 distinct epochs could be
timed, at least 3 are needed; the archive values are used.
Passing 3 curves in 1 filter to TransitFit: nlive 800, 8 processes.
```

## The cache

Reductions are cached **outside the run folder**, in `firefly/data/hst/<planet>/iraclis-<version>/`, so a later fit of
the same planet skips the reduction. The first run prints `iccz30: 79 files downloaded` and `iccz30: reducing` for each
visit instead. The first time, Iraclis fetches its calibration files (about 530 MB) into your home folder with its own
downloader, and a visit is about 200 MB; three visits took 27.6 minutes in all (Iraclis 1.5.4).

`reduce_hst('wasp43b')` reduces and caches the visits without fitting them and returns the cache folder.

## Which visits

- Without `hst_visits`, Firefly keeps the **dedicated transit visits** only: a whole transit after the first orbit, no
  secondary eclipse in the visit, and at most five orbits. Eq. 29 was validated on four-orbit visits.
- WASP-43 b's two eight-orbit phase-curve visits (`iccza7`, `iccza9`) are left out unless you name them in `hst_visits`; a
  named visit of more than five orbits is fitted with a warning. **The limit of five has no published support**; it is the
  boundary of what was tested.
- The band is Iraclis' white light, 1100 to 1650 nm, one TransitFit filter for all visits. G141 only.
- With three or more visits TransitFit fits in `folded` mode, as the paper did; with fewer the fit is `all`
  ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).

## What to expect

The three visits of WASP-43 b (HST programme 13467) gave a/R\* 4.61 ± 0.06, i 81.3 ± 0.2 and Rp/R\* 0.1590 ± 0.0005 in the
run above. The TransitFit paper's six visits and a narrower band give 4.951, 82.44 and 0.15764 (Table 6); Kreidberg et al.
(2014) give 4.872, 82.1 and 0.1597. **The a/R\* gap is unexplained** ([ADR 0011](../adr/0011-hst-wfc3-systematics.md)). The
sampler is unseeded: a second run gave 4.62 ± 0.06, 81.3 ± 0.2 and 0.1589 ± 0.0006. A narrower band gives noisier geometry: one
21 nm bin of the same visits gave a/R\* 4.12 ± 0.18, i 79.8 ± 0.7 and Rp/R\* 0.1609 ± 0.0013 in an earlier run.

## Things to know

- The fitted detrending coefficients in the results tables are `q`, five per visit in [-1, 1], that map to the model's
  s, v1, v2, a and b (`firefly.missions.hst_systematics.coefficients`).
- HST curves are **not** used for the data ephemeris (their ramps bias a time), so a fit of HST alone reports "No data
  ephemeris" and uses the archive's. The limb-darkening uncertainty is inflated by 10, as the paper does for all of its systems.
- HST can join other missions in one fit (`mission=['tess', 'jwst', 'hst']`, [ADR 0014](../adr/0014-hst-in-a-joint-fit.md),
  Firefly's own extension). **Treat such a result with care**: the first real run of all four kinds of data (HAT-P-26 b,
  example 07) did not converge in its shared geometry, and neither the period-drift warning nor the fold-alignment report
  noticed. Compare the shared a/R\* and inclination with each filter's own fit before using them.
- Before 0.25 the visits had to be reduced by hand and passed as an external curve with `systematics='wfc3'`; that route is no
  longer accepted.
