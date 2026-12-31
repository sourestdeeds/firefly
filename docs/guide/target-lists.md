# Finding planets to fit

A planet can only be fitted with TESS if it has suitable lightcurves, as well as enough information in the archives to generate the priors. Firefly
includes lists of planets which satisfy both, and the functions used to create them.

```python
from firefly import tess, tess_candidate, gen_tess, mast

tess(archive='eu', survey='WASP')   # the viable targets whose names contain 'WASP'
mast('wasp43b')                     # what MAST holds for one planet
```

- `tess(archive='eu', survey=None)` returns the list of planets included with Firefly. Setting `survey` keeps only those with matching names, such as
  `'WASP'`. To fit all of them, see [fitting every TESS planet](queue.md#fitting-every-tess-planet).
- `mast(target)` shows all of the TESS data available for a single planet, as shown in [the functions](../reference/functions.md#mast).
- `tess_candidate()` groups all candidates by the number of sectors in which they were observed.
- `gen_tess(archive='nasa', cadence=120)` creates a new list, by counting the SPOC lightcurves on MAST for every planet in the archive and estimating the
  number of transits. This is saved as `ML_nasa_tess_viable.csv.xz` in `firefly_runs/data`, and in the package itself. As MAST is searched once for every
  planet, it takes a long time.

Before fitting a planet, it is useful to check its priors with `priors('<planet>')`, as described in [priors](priors.md).

## Downloading the lightcurves by hand

In instances where the correct planet is not found by Firefly, the lightcurves can be downloaded and extracted from MAST by using the following code
snippet:

```python
from firefly.missions import TessMission
import os

exoplanet_name = "WASP-91 b"
tic_id = "238176110"

exo_folder = f"{exoplanet_name}"
os.makedirs(exo_folder, exist_ok=True)

csv_in_dir, sector_list = TessMission(
    exoplanet_name,
    exo_folder,
    cache=False,
    hlsp=["SPOC"],
    cadence=120,
    bitmask="default",
    tic_id=tic_id,
).download()

print(f"CSV files saved in {csv_in_dir}")
```

These lightcurves can be split into epochs using `firefly.transitfit.split_lightcurve_file`.
