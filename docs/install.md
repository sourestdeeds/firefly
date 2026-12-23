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

## Multi-process fits

A fit uses the cores of the machine less 2, at most 8, unless you give `nprocs` ([ADR 0068](adr/0068-defaults-that-are-tested.md)). Nothing needs to be set or guarded for that (version 0.35, [ADR 0044](adr/0044-worker-guards.md)). Firefly
sets up its worker processes itself:

1. On macOS and Windows a worker process normally starts by importing the script again, so that a script without
   `if __name__ == '__main__':` would run the whole pipeline in every worker. Firefly leaves that import out for the life of
   its pools, so a script of one line is enough.
2. The BLAS thread variables (`OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS`) are set to 1
   for the workers, unless the user has set them. An earlier version asked for this before Python was started, because a hang of
   the workers was once seen without it; that hang has not been reproduced since, and the limit is protective.

```python
from firefly import firefly

firefly('wasp43b')               # the cores less 2, at most 8
firefly('wasp43b', nprocs=4)     # or as many as you say
```

The one exception is a script that defines its own detrending model: a worker must import the script to find the model, so the guard
`if __name__ == '__main__':` is still needed there, and Firefly then leaves the import in.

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
