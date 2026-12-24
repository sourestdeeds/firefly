# Missions

Each source of lightcurves is known as a mission. A mission finds the data for a planet, downloads it, and saves each lightcurve in the form required by TransitFit. To choose
one or more, provide `mission` with a name or a list of names. All of the names available are found in `MISSIONS`:

```python
from firefly.missions import MISSIONS

print(sorted(MISSIONS))
```

```
['cheops', 'external', 'hst', 'jwst', 'k2', 'kepler', 'tess']
```

| Name | Class | Data | Filters | Guide |
|---|---|---|---|---|
| `'tess'` | `TessMission` | SPOC 120 second lightcurves (PDCSAP) from MAST | One, using the measured transmission | [TESS](../guide/tess.md) |
| `'jwst'` | `JwstMission` | White-light curves from MAST, or created from the spectra where these are unusable | One for each mode, approximated by a box. For NIRSpec G395H, the two detectors are separate where one is created from the spectra | [JWST](../guide/jwst.md) |
| `'hst'` | `HstMission` | WFC3 G141 observations from MAST, reduced with Iraclis | One, 1100 to 1650 nm | [Hubble WFC3](../guide/hst.md) |
| `'kepler'` | `KeplerMission` | PDCSAP lightcurves from MAST | One, 415 to 890 nm | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'k2'` | `K2Mission` | As for Kepler. This is experimental | One | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'cheops'` | `CheopsMission` | Lightcurves from DACE | One, 365 to 1015 nm | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'external'` | `ExternalMission` | Files provided by the user | As described by the user | [Your own lightcurves](../guide/own-curves.md) |

## Attributes of a mission

Several of the defaults depend on the mission, and are set as attributes of its class. If more than one mission is used, the most cautious value is chosen.

| Attribute | Meaning |
|---|---|
| `alone_as_before` | Only true for TESS. When used on its own, the detrending limits are ±1000 electrons per second (as a fraction of the flux of the star, unless `level_bound=False`), there is no additional scatter term, and the uncertainty on the limb darkening is unchanged |
| `ldtk_multiplier` | The factor by which the uncertainty on the limb darkening is increased. This is 10 for JWST and HST, and 1 otherwise. The largest value is used |
| `timed` | Whether the lightcurves are used to measure the ephemeris. This is false for HST, as the ramps affect the measured times |
| `exposure` | The length of each exposure, over which the model is averaged. This is set for the long cadence data of Kepler and K2, and by the user for their own lightcurves |
| `jumps` | Whether the residuals are searched for sudden jumps. This is only true for JWST ([ADR 0077](../adr/0077-sudden-jumps.md)) |
| `outliers` | Whether the lightcurves are searched for points which are far from their neighbours. This is only true for JWST and CHEOPS ([ADR 0080](../adr/0080-leave-out-bad-points.md)) |
| `slow_noise` | Whether `correlated_noise=True` applies to the lightcurves. This is only true for JWST and CHEOPS ([ADR 0081](../adr/0081-correlated-noise.md)) |
| `trend_limit` | The detrending limits when `level_bound` is used. These are calculated from the flux of the star for TESS, and from the length of the lightcurves otherwise ([ADR 0062](../adr/0062-level-bound-for-every-mission.md)) |

## Adding a telescope

To add a new telescope, create a subclass of `Mission` and add it to `MISSIONS`, as described in [development](../development.md#adding-a-telescope).

```{eval-rst}
.. autoclass:: firefly.missions.base.Mission
   :members: fetch, from_config, density_cadence
   :no-index:
```
