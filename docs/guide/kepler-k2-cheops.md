# Kepler, K2 and CHEOPS

Firefly can also fit the public lightcurves from Kepler, K2 and CHEOPS, using `mission='kepler'`, `'k2'` or `'cheops'`. These can
be fitted on their own, or together with any other mission.

```python
from firefly import firefly

firefly('kelt11b', mission='cheops')
firefly('tres2b', mission='kepler', curve_sample=0.1)
```

## The data

| Mission | Source | Data used |
|---|---|---|
| `kepler` | MAST | The PDCSAP flux, with all flagged data removed |
| `k2` | MAST | As for Kepler |
| `cheops` | DACE, through `dace-query` | The default aperture from the most recent version of each visit, with flagged data removed |

- For Kepler, the cadence is set with `kepler_cadence`. The default is `'long'`, which has an exposure time of around 29.4 minutes
  and is available for every quarter. Setting this to `'short'` uses an exposure of around 1 minute, for the quarters where it is
  available. Only one can be used in each fit.
- K2 is experimental, and prints a warning. The literature suggests that its PDCSAP flux does not fully correct for the movement
  of the telescope. No fit has been made with it yet.

## Long exposures

Over a 30 minute exposure, the start and end of a transit are smoothed out. If this is ignored, the shape of the transit will be
wrong. To account for it, the model is averaged over the length of each exposure, using enough steps to keep the error below half
a sigma (Kipping, 2010, arXiv:1004.3741).

## Filters

Each telescope has its own filter, taken from the pycheops package. The Kepler filter covers 415 to 890 nm, measured at 5% of its
maximum, against 423 to 897 nm given by Koch et al. (2010, arXiv:1001.0268). The CHEOPS filter covers 365 to 1015 nm, and has not
been compared with a published value.

## Example output

The first example is KELT-11 b, observed by CHEOPS. Of the 14 visits, only one contains a transit:

```
CHEOPS: 14 visits of KELT-11 b, newest version of each, 1.7 arcsec from the archive position.
Cut 14 epochs from 14 files: kept 1, discarded 13 with no data within 0.25 x T14 of a predicted transit (...
Light curves: 1 in 1 filter.
  CHEOPS    1 curve    1512 points
Transit in the data: CHEOPS, depth 0.82 +- 0.019 of the expected, S/N 42 from 1 curve, lasting 7.13 h.
...
                fit                       archive (NASA)      difference
Rp/R*           0.04591 +0.00126 −0.00074
a/R*            5.13 +0.23 −0.44          4.98                +0.3 σ
inclination     86.4 +2.4 −2.6 °          85.300 ± 0.020 °    +0.4 σ
b               0.32 +0.19 −0.21
```

The second is TrES-2 b, observed by Kepler:

```
Kepler: 15 quarters of kplr011446443 (0 short cadence).
Cut 452 epochs from 15 files: kept 344, discarded 108 with no data within 0.25 x T14 of a predicted transit (...
Light curves: 344 in 1 filter.
  Kepler  344 curves   10389 points
curve_sample 0.1 keeps 35 of 344 curves.
...
The model is averaged over the length of each exposure: filter 0, 27.1 min in 7 steps.
...
                fit                       archive (NASA)      difference
Rp/R*           0.12792 ± 0.00028
a/R*            7.706 +0.022 −0.021       6.850               +40.7 σ
inclination     83.679 +0.032 −0.031 °    83.57 ± 0.14 °      +0.8 σ
b               0.8483 ± 0.0019
```

## Comparison with published results

The two fits above each used 800 live points. The results were compared with a consensus of the values in the NASA
archive.

For TrES-2 b, 35 of the 344 Kepler lightcurves were fitted in around 85 minutes. The a/R\*, inclination and Rp/R\* are all within
1.5 sigma of the consensus values of 7.94, 83.89 and 0.1254. This fit and an earlier one are both slightly further from the consensus than
a fit using TESS. The a/R\* of 6.85 shown for the archive differs from all of the published values used in the consensus, which lie between
7.62 and 8.45, and so the large difference in the output is not a fault in the fit.

For KELT-11 b, the single CHEOPS visit was fitted in 10 minutes. The Rp/R\* of 0.0459 is 2.8 sigma below the consensus of 0.0512, and an
earlier fit was 3.4 sigma below it. There are several likely reasons for this:

- The published values range from 0.0464 to 0.0519, a wider spread than the error on the consensus suggests.
- A single visit is not enough to measure the geometry. The two fits found an impact parameter of 0.32 and 0.05, against the consensus
  of 0.40, and a value which is too small can reduce Rp/R\* by around 0.002.
- The visit contains a bump of around 1,600 ppm over 20 exposures, caused by scattered light, which Firefly does not remove.

The full comparison is given in [ADR 0028](../adr/0028-kepler-k2-cheops.md).

## Limitations

- CHEOPS rotates as it orbits, which causes changes in the flux related to its roll angle. These are not corrected.
- The errors given by CHEOPS are too small. In the visit above, the true scatter outside of the transit was 2.7 times larger.
- K2 is experimental, as described above.
