# Finding targets

Firefly ships lists of planets that have enough TESS data to fit, built from MAST and the archives.

```python
from firefly import tess, tess_candidate, gen_tess, mast

tess(archive='eu', survey='WASP')   # the viable targets whose names contain 'WASP'
mast('wasp43b')                     # what MAST holds for one planet
```

- `tess(archive='eu', survey=None)` lists the viable TESS targets shipped with the package (the `{archive}_tess_viable.csv` file),
  optionally keeping the names that contain `survey`.
- `tess_candidate()` finds all candidate TIC ids and groups them by the number of sectors observed.
- `gen_tess(archive='nasa', cadence=120)` counts the SPOC products on MAST for every planet in the archive and writes the table, with
  an estimated number of transits, to `ML_nasa_tess_viable.csv.xz` under the package data and `./firefly/data`. It queries MAST once per
  planet and takes a long time.
- `mast(target)` prints every TESS time-series product MAST has for one planet (see [the output](../reference/functions.md#mast)).

Before fitting a target, [check what the priors will be](priors.md) with `priors('<planet>')`.

For a single target that Firefly does not find, you can download and extract the light curves from MAST yourself with
`TessMission` (the `firefly.missions` class that does it for a fit):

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

These light curves can be split into epochs with `transitfit.split_lightcurve_file`.
