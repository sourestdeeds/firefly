# Using your own lightcurves

Lightcurves from any other source, such as a ground-based telescope, can also be fitted with Firefly. This requires only a file
containing the time, flux and error of each point, and a description of how to read it. They can be fitted on their own, or
together with data from other missions.

```python
from firefly import firefly

curves = [dict(
    path='table4.txt', format='mrt', time_system='BJD_TDB', detrended=True,
    columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
    filters={'g': {'profile': 'SLOAN_g.csv', 'unit': 'angstrom'},
             'r': {'profile': 'SLOAN_r.csv', 'unit': 'angstrom'}})]
firefly('hatp26b', mission='external', external_curves=curves, seed=1, nlive=800)
```

Each file is described by a dictionary, and these are given as a list to `external_curves`. The list can also be saved as a JSON
file, and the name of the file given instead. The description is checked before anything is downloaded, so any mistake is
reported immediately.

For each file, Firefly will:

- Split the data into separate epochs.
- Divide each lightcurve by its median.
- Add the filters to TransitFit.
- Fit a baseline to each lightcurve, unless `detrended` is set.

## Describing a file

| Field | Meaning |
|---|---|
| `path` | The location of the file |
| `format` | Either `'csv'`, or `'mrt'` for the machine-readable tables published by journals. A csv file should have the columns `Time`, `Flux` and `Flux err`, unless `columns` is given |
| `time_system` | Required. Only `'BJD_TDB'` is accepted. As the time system cannot be determined from the values, it must be stated by the user |
| `time_offset` | A constant to add to the times, if the file gives BJD with a constant removed, for example 2450000, or 2457000 for BTJD |
| `columns` | The names of the columns in the file for `time`, `flux`, `error` and, where present, `epoch` and `filter` |
| `filter` | The filter for the whole file, given as `[low, high]` in nm, or as a profile |
| `filters` | The filter for each value in the filter column, for files with more than one |
| `detrended` | Set to `True` if trends have already been removed. The default is `False` |
| `exposure` | The length of each exposure in minutes, or the width of each bin. See [long exposures](#long-exposures) |
| `name` | A name for the data. The default is the name of the file, and each must be different |

A profile describes the transmission of a filter, and is given as `{'profile': path, 'unit': 'nm'}`. The file should be a csv with a
header, followed by columns for the wavelength and the transmission. The unit can be `'nm'`, `'angstrom'` or `'m'`, and must be
provided.

If the file has an `epoch` column, this is used to separate the transits. Otherwise the data is split using the ephemeris of the
planet, in the same way as TESS. Within a JSON file, paths are relative to the location of that file.

Many of the lightcurves used by SPEARNET are published alongside their articles, and can be used directly. The example above uses
those of HAT-P-26 b from A-thano et al. (AJ 166, 223). Further sources are listed in
[ADR 0009](../adr/0009-external-light-curves.md).

## Long exposures

If each point covers 10 or 30 minutes, the start and end of the transit are smoothed out, and a model which ignores this will have
the wrong shape. For a transit without noise and a 30 minute exposure, ignoring it changed Rp/R\* by 9% and a/R\* by 31%. To account
for this, provide the length of the exposure:

```python
curves = [dict(path='long_cadence.csv', format='csv', time_system='BJD_TDB', filter=[500, 1000], exposure=30)]
```

The model is then averaged over any exposure longer than 2 minutes, in the same way as for
[Kepler](kepler-k2-cheops.md#long-exposures). As the value is in minutes, one which is much longer than the time between points is
rejected, since it was probably given in seconds.

Lightcurves which share a filter but have different exposures are treated as two filters, each with its own Rp/R\*
([ADR 0062](../adr/0062-level-bound-for-every-mission.md)).

## Limb darkening

The uncertainty on the limb darkening is increased by a factor of 10 when JWST or HST is included in the fit. For all other data it
is unchanged. A different value can be set with `ldtk_uncertainty_multiplier`.

## Very precise data

For very precise data, a fit can finish without finding the transit, as explained in
[the sampler](sampler.md#detrending-and-normalisation). To prevent this, set `level_bound=0.05`, which restricts the level of each
lightcurve.

Settings similar to these were tested on simulated lightcurves from PLATO. All 8 transits were recovered, where none were without
them, with a median difference in the radius of 3.4%. The option has not yet been tested on real data provided by a user, and is
disabled by default ([ADR 0062](../adr/0062-level-bound-for-every-mission.md)).

## Combining with other missions

To fit the lightcurves together with another mission, include both in the list:

```python
firefly('hatp26b', mission=['tess', 'external'], external_curves=curves)
```

If `'external'` is included then `external_curves` must also be given, and vice versa. The considerations for this type of fit are
described in [fitting several missions](joint-fits.md).

Hubble WFC3 data should not be provided in this way, as it is now reduced and fitted by [`mission='hst'`](hst.md).
