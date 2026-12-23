# Missions

A **mission** is one source of light curves: it finds the data, downloads it and writes the curves that TransitFit
reads. `mission=` takes one name or a list. The names are the keys of `firefly.missions.MISSIONS`.

```python
from firefly.missions import MISSIONS

print(sorted(MISSIONS))
```

```
['cheops', 'external', 'hst', 'jwst', 'k2', 'kepler', 'tess']
```

| `mission=` | Class | Data | Filters | Guide |
|---|---|---|---|---|
| `'tess'` | `TessMission` | SPOC 120 s light curves (PDCSAP) from MAST | one, the TESS transmission curve | [TESS](../guide/tess.md) |
| `'jwst'` | `JwstMission` | Stage 3 white-light curves from MAST, summed from the stage 3 spectra where they are unusable | one per instrument mode, a boxcar bandpass in nm (NIRSpec G395H: one for each detector where MAST's flux of one is unusable) | [JWST](../guide/jwst.md) |
| `'hst'` | `HstMission` | WFC3/IR G141 visits from MAST, reduced with Iraclis | one, 1100 to 1650 nm | [Hubble WFC3](../guide/hst.md) |
| `'kepler'` | `KeplerMission` | PDCSAP light curves from MAST | one, 415 to 890 nm | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'k2'` | `K2Mission` | The same product (experimental) | one | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'cheops'` | `CheopsMission` | DRP light curves from DACE | one, 365 to 1015 nm | [Kepler, K2 and CHEOPS](../guide/kepler-k2-cheops.md) |
| `'external'` | `ExternalMission` | Files you supply | as many as you describe | [Your own curves](../guide/own-curves.md) |

## What a mission decides

The defaults that depend on the mission are attributes of its class (ADR 0029, step 4), so that a mix of missions takes
the rule of the most demanding one:

| Attribute | Meaning |
|---|---|
| `alone_as_before` | TESS only: when it is the only mission its earlier settings hold: raw flux, ±1000 detrending limits, no jitter term, no LDTk multiplier |
| `ldtk_multiplier` | 10 for JWST and HST, 1 otherwise; the largest of the fitted missions wins |
| `timed` | Whether its curves are timed for the data ephemeris (False for HST, whose ramps bias a time) |
| `exposure` | The exposure the model is integrated over (long-cadence Kepler and K2). Your own curves state theirs for each entry, and `FilterSet.add` keeps it for the filter |
| `trend_limit` | The detrending limit of a filter when `level_bound` is on: from the star's flux for TESS, from the length of the curves for the others ([ADR 0062](../adr/0062-level-bound-for-every-mission.md)) |

## Adding a telescope

Subclass `Mission` (`fetch`, and `from_config` and `density_cadence` if the defaults do not fit) and add it to `MISSIONS`.
`firefly/missions/jwst.py` is a full example. See [development](../development.md).

```{eval-rst}
.. autoclass:: firefly.missions.base.Mission
   :members: fetch, from_config, density_cadence
   :no-index:
```
