# Kepler, K2 and CHEOPS

`mission='kepler'`, `'k2'` and `'cheops'` fit the public light curves of those telescopes, alone or with any other
mission ([ADR 0028](../adr/0028-kepler-k2-cheops.md)).

```python
from firefly import firefly

firefly('kelt11b', mission='cheops')
firefly('tres2b', mission='kepler', curve_sample=0.1)
```

| Mission | Source | What is used |
|---|---|---|
| `kepler` | MAST | PDCSAP flux, quality flag 0, BKJD times. `kepler_cadence='long'` (about 29.4 minutes, every quarter) or `'short'` (about 1 minute, only the quarters that have it): one cadence per fit, so that a filter has one exposure |
| `k2` | MAST | The same product. **Experimental**: it prints a warning, because the K2 literature says the Kepler team's PDCSAP product is not enough for K2's pointing systematics. No K2 fit has been run |
| `cheops` | The DACE archive (`dace-query`) | The pipeline's default aperture, the newest version of each visit, BJD in TT, the pipeline's event flags |

Long-cadence points are modelled as integrated over their exposure, with the number of sub-exposures chosen so that the
model's own integration error stays under half a sigma (Kipping's criterion, arXiv:1004.3741). Each telescope is one
TransitFit filter with its own band, taken from the response table shipped with pycheops (GPL-3.0, with no stated origin):
above 5% of its maximum the Kepler band runs from 415 to 890 nm (Koch et al., arXiv:1001.0268, give 423 to 897) and the
CHEOPS band from 365 to 1015 nm (**not compared with a published number**).

## Real output

```
CHEOPS: 14 visits of KELT-11 b, newest version of each, 1.7 arcsec from the archive position.
Cut 14 epochs from 14 files: kept 1, discarded 13 with no data within 0.25 x T14 of a predicted transit (...
Light curves: 1 in 1 filter.
  CHEOPS    1 curve    1512 points
```

```
Kepler: 15 quarters of kplr011446443 (0 short cadence).
Cut 452 epochs from 15 files: kept 340, discarded 112 with no data within 0.25 x T14 of a predicted transit (...
Light curves: 340 in 1 filter.
  Kepler  340 curves   12137 points
...
Long cadence curves are integrated over their exposure: filter 0: 27.1 min in 81 sub-exposures (5 TransitFit modules).
```

## What the first fits gave

One run each at `nlive=800` ([ADR 0028](../adr/0028-kepler-k2-cheops.md) has the table and the scoring):

- **TrES-2 b on Kepler** (34 of 340 curves, 172 minutes): a/R\* 7.758 ± 0.022, i 83.74 ± 0.03, Rp/R\* 0.12754 ± 0.00028. Each is a
  little further from the NASA consensus than the TESS-only baseline (0.8, 0.35 and 1.2 sigma against 0.1, 0.2 and 0.3), none
  beyond 1.2 sigma.
- **KELT-11 b on CHEOPS** (one transit visit, 9.6 minutes): Rp/R\* 0.0452 ± 0.0011, 3.4 sigma below the consensus 0.0512,
  whose error is narrower than the spread of the published values (0.0464 to 0.0519). One visit does not measure the
  geometry (Firefly's fit has b 0.05, the consensus 0.40, which changes the depth by about 0.002). The visit also holds a
  scattered-light bump in roll angle (20 exposures about 1,600 ppm high) that Firefly does not remove.

## Limits

- No roll-angle or other decorrelation terms are fitted for CHEOPS ([ADR 0028](../adr/0028-kepler-k2-cheops.md) explains
  why none was built). The pipeline's CHEOPS errors are underestimated (2.7 times in that visit's out-of-transit data).
- K2 is experimental.
