# Install

Firefly needs `git` and Python 3.10 or newer. It uses [TransitFit](https://github.com/SPEARNET/TransitFit) from a fork
of SPEARNET's repository, pinned to a commit: their code plus one fix to how folded fits combine the period and t0
(see [ADR 0022](adr/0022-joint-folding-ephemeris.md)). The TransitFit release on PyPI is no longer maintained, so Firefly
installs from a clone, which brings the pinned TransitFit with it.

```bash
git clone https://github.com/sourestdeeds/firefly.git
cd firefly
pip install .
```

```{warning}
The `firefly-tess` package on PyPI is **not** built from this configuration and still depends on the PyPI TransitFit.
Install from a clone.
```

The dependencies are declared in `pyproject.toml`, the only place they are listed. They include Iraclis, which the
Hubble WFC3 mission runs in your Python process, and `dace-query`, which the CHEOPS mission uses to read the DACE archive.
The distribution is named `firefly-tess`; the package you import is `firefly`.

## Where files go

A run writes under `./firefly/` in the **current directory**, so start Python from a folder you are happy to fill
(fits download light curves and write many files). The archives are cached and re-downloaded when the cached copy
is more than 7 days old.

```{important}
Run fits from a directory that is **not** the repository root. A folder named `firefly` in the directory you start
from shadows the installed package.
```

## Before a multi-process fit

With `nprocs` above 1, two things matter. Both are repeated in [the troubleshooting list](troubleshooting.md).

1. Start Python with the BLAS thread counts limited, or the worker processes can sit idle indefinitely:

   ```bash
   OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_fit.py
   ```

2. Call `firefly()` from a script under `if __name__ == '__main__':`. On macOS and Windows each worker process starts
   by importing your script again, so without the guard every worker runs the whole pipeline too. The guard is not
   needed with `nprocs=1`.

```python
from firefly import firefly

if __name__ == '__main__':
    firefly('wasp43b', nprocs=8)
```

## Check the installation

```python
import firefly
print(firefly.__version__)

from firefly.missions import MISSIONS
print(sorted(MISSIONS))
```

```
0.34.2
['cheops', 'external', 'hst', 'jwst', 'k2', 'kepler', 'tess']
```

The first line is the version this documentation was built for; yours may be newer.

## Upgrading from 0.9

The old private modules are gone, and a few functions that nothing used, or that did not run, were removed.

| Before | Now |
|---|---|
| `from firefly._archive import priors, tess, tess_candidate, gen_tess` | `from firefly import priors, tess, tess_candidate, gen_tess` |
| `from firefly._utils import mast` | `from firefly import mast` |
| `from firefly._plot import oc, oc_fold` | `from firefly import oc, oc_fold` |
| `from firefly._utils import _fits` (manual MAST download) | `from firefly.missions import TessMission`, then `TessMission(...).download()` |
| `discover`, `plot_epoch`, `mw`, `lc_plot`, `clip`, `spearnet_archive_ld_params` | Removed. `discover` always raised `NameError` and `plot_epoch` failed under pandas 3 |
| `main.py`, `run.py`, `runray.py`, `firefly.ipynb` in the top folder | Moved to `legacy/`, which is not supported |
| `lightkurve`, `pyastronomy` dependencies | No longer needed |

Why the code is organised as it is, and what changed on the way, is in the [design decisions](design-decisions.md) and
in [what differs from the pre-rewrite code](legacy-differences.md).
