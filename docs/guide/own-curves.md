# Your own light curves

Reduced light curves from any source (a ground telescope, anything with a time, a flux and an error) can be fitted as
more TransitFit filters, alone or with TESS, JWST and the others. Describe each file in a list of dicts, or in a JSON
file holding one, and name `'external'` in `mission`.

```python
from firefly import firefly

curves = [dict(
    path='table4.txt', format='mrt', time_system='BJD_TDB', detrended=True,
    columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
    filters={'g': {'profile': 'SLOAN_g.csv', 'unit': 'angstrom'},
             'r': {'profile': 'SLOAN_r.csv', 'unit': 'angstrom'}})]
firefly('hatp26b', mission='external', external_curves=curves, seed=1, nlive=800)
```

Firefly reads each file, writes one curve per epoch, normalises it by its median, registers each filter and tells
TransitFit not to detrend curves marked `detrended`. Mistakes in an entry stop the run **before** any download, and the
message names the entry.

## The fields of an entry

| Field | Meaning |
|---|---|
| `path` | The data file |
| `format` | `'csv'` (columns `Time`, `Flux`, `Flux err` unless `columns` says otherwise) or `'mrt'`, the machine-readable table of a journal |
| `time_system` | **Required.** Only `'BJD_TDB'` is accepted: Firefly will not guess the system, and rejects times that are not Julian dates |
| `time_offset` | If the file gives BJD minus a constant (2450000, or 2457000 for BTJD), the constant to add |
| `columns` | A map of `time`, `flux`, `error` and, if present in the file, `epoch` and `filter` to the file's column names |
| `filter` | The band of the whole file: `[low, high]` in nm, or a profile (below) |
| `filters` | A map from each value of the file's filter column to its band |
| `detrended` | `True` if trends were already removed, so that TransitFit is told not to detrend (default `False`) |
| `name` | A name for the entry (default the file's name); names must differ |

A **profile** is `{'profile': path, 'unit': 'nm' | 'angstrom' | 'm'}`: a csv with a header line, then wavelength and
transmission. The unit is required because it cannot be told from the numbers.

- A file **with an `epoch` column** gives one curve per filter and epoch, used as it is. A file **without one** is cut into
  epochs with the planet's ephemeris, as for TESS.
- Relative paths in a JSON file are taken relative to that file.
- The limb-darkening uncertainty is inflated by 10 when JWST or HST is in the fit (the TransitFit paper does so for all of its systems, ground-based ones included);
  other data keep 1 unless you pass `ldtk_uncertainty_multiplier`.
- Data for the SPEARNET planets are published as tables with the journal articles; see
  [ADR 0009](../adr/0009-external-light-curves.md) for where. The SPEARNET HAT-P-26 b light curves of A-thano et al. (AJ 166, 223)
  are an `'mrt'` table.

## With another mission

```python
firefly('hatp26b', mission=['tess', 'external'], external_curves=curves)
```

An `'external'` mission needs `external_curves` and the other way round; either alone stops the run before it starts.
See [fitting several missions](joint-fits.md).

## Hubble data

Hubble WFC3 is no longer an external entry. `mission='hst'` finds, reduces and fits the visits itself
([Hubble WFC3](hst.md)); the old `systematics='wfc3'` entry is refused.
