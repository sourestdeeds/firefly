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
```

The second is TrES-2 b, observed by Kepler:

```
Kepler: 15 quarters of kplr011446443 (0 short cadence).
Cut 452 epochs from 15 files: kept 340, discarded 112 with no data within 0.25 x T14 of a predicted transit (...
Light curves: 340 in 1 filter.
  Kepler  340 curves   12137 points
...
Long cadence curves are integrated over their exposure: filter 0: 27.1 min in 7 sub-exposures (5 TransitFit modules).
```

## Comparison with published results

One fit was made for each telescope, with 800 live points. The results were compared with a consensus of the values in the NASA
archive.

For TrES-2 b, 34 of the 340 Kepler lightcurves were fitted in 172 minutes. This gave an a/R\* of 7.758 ± 0.022, an inclination of
83.74 ± 0.03 and an Rp/R\* of 0.12754 ± 0.00028. All three are within 1.2 sigma of the consensus, although slightly further from it
than the fit using TESS.

For KELT-11 b, the single CHEOPS visit was fitted in 9.6 minutes, and gave an Rp/R\* of 0.0452 ± 0.0011. This is 3.4 sigma below the
consensus of 0.0512, for which there are several likely reasons:

- The published values range from 0.0464 to 0.0519, a wider spread than the error on the consensus suggests.
- A single visit is not enough to measure the geometry. The fit found an impact parameter of 0.05 against the consensus of 0.40,
  which changes Rp/R\* by around 0.002.
- The visit contains a bump of around 1,600 ppm over 20 exposures, caused by scattered light, which Firefly does not remove.

The full comparison is given in [ADR 0028](../adr/0028-kepler-k2-cheops.md).

## Limitations

- CHEOPS rotates as it orbits, which causes changes in the flux related to its roll angle. These are not corrected.
- The errors given by CHEOPS are too small. In the visit above, the true scatter outside of the transit was 2.7 times larger.
- K2 is experimental, as described above.
