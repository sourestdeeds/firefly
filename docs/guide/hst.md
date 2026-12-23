# Hubble WFC3

Observations made with the Wide Field Camera 3 (WFC3) on the Hubble Space Telescope (HST) are more difficult to fit than those
from TESS. The flux rises in a ramp during each orbit, drifts slowly over the visit, and differs slightly between forward and
reverse scans. These effects must be removed before a transit can be measured.

With `mission='hst'`, Firefly performs each of the necessary steps:

- Find the visits which contain a transit on MAST, using the G141 grism.
- Download and reduce them with [Iraclis](https://github.com/ucl-exoplanets/Iraclis).
- Discard the first orbit of each visit, and the first exposure of every other orbit.
- Fit the transit along with the instrumental effects, using the model given in the TransitFit paper (Hayes et al., 2021,
  arXiv:2103.12139, Section 3.4, Equation 29).

```python
from firefly import firefly

firefly('wasp43b', mission='hst', hst_visits=['iccz30', 'iccz31', 'iccz32'], nlive=800)
```

The output below is from a second run of this example, where the visits had already been reduced.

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

## Reduced data

Reducing the data is slow, so the results are kept in `firefly/data/hst/<planet>/iraclis-<version>/` and used again in later fits.
Three visits took 27.6 minutes to download and reduce, using Iraclis 1.5.4. Each visit is around 200 MB, and Iraclis also
downloads around 530 MB of calibration files to the home folder the first time it is used.

To reduce the visits of a planet without fitting them, use `reduce_hst('wasp43b')`, which returns the location of the results.

## Choosing the visits

By default, only visits dedicated to a transit are used. These must contain a whole transit after the first orbit, have no
secondary eclipse, and last no more than five orbits. Any visits which are left out are listed in the output, along with the
reason.

The limit of five orbits is a choice made by Firefly, as the model was only tested on visits with four orbits. For WASP-43 b it
excludes the two visits which observed a full phase curve, `iccza7` and `iccza9`. To include a visit regardless, name it in
`hst_visits`, in which case a warning is given.

All visits share a single filter, covering 1100 to 1650 nm. With three or more visits the lightcurves are folded, as in the
TransitFit paper, and with fewer they are all fitted together
([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).

## Comparison with published results

The table below compares the fit above with published values for WASP-43 b.

| Source | a/R\* | Inclination (deg) | Rp/R\* |
|---|---|---|---|
| Firefly, three visits (programme 13467) | 4.61 ± 0.06 | 81.3 ± 0.2 | 0.1590 ± 0.0005 |
| Firefly, repeated | 4.62 ± 0.06 | 81.3 ± 0.2 | 0.1589 ± 0.0006 |
| TransitFit paper, six visits and a narrower band (Table 6) | 4.951 | 82.44 | 0.15764 |
| Kreidberg et al. (2014) | 4.872 | 82.1 | 0.1597 |

We can see that Rp/R\* agrees well, yet a/R\* is lower than expected. The reason for this has not been found
([ADR 0011](../adr/0011-hst-wfc3-systematics.md)). Using a narrower band does not help, as a single 21 nm bin of the same visits
gave a noisier result, with an a/R\* of 4.12 ± 0.18, an inclination of 79.8 ± 0.7 and an Rp/R\* of 0.1609 ± 0.0013.

## Limitations

- The ramps affect the measured time of each transit, so HST data is not used to improve the ephemeris. A fit of HST alone will
  therefore print `No data ephemeris`, and use the archive values.
- The uncertainty on the limb darkening is increased by a factor of 10, as in the TransitFit paper.
- The detrending coefficients in the results are scaled to lie between −1 and 1, with five for each visit. To convert them to the
  parameters of the model, use `firefly.missions.hst_systematics.coefficients`.
- HST can be combined with other missions, for example `mission=['tess', 'jwst', 'hst']`, but the result should be treated with
  care. The first fit of this kind did not converge, and gave no warning. Always compare the shared a/R\* and inclination with
  separate fits of each mission ([ADR 0014](../adr/0014-hst-in-a-joint-fit.md)).

In versions before 0.25, HST data had to be reduced by hand and provided with `systematics='wfc3'`. This is no longer accepted. The
design of the mission is described in [ADR 0032](../adr/0032-hst-as-a-mission.md).
