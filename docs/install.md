# Installation

Firefly requires Python 3.10 or newer, and is installed with `pip`. It is best to use a new environment, as Firefly has a large number of
dependencies.

```bash
pip install firefly-transitfit
```

The version on PyPI is an early release. To install the latest version of the code instead, which requires `git`, use:

```bash
pip install git+https://github.com/sourestdeeds/firefly.git
```

To change the code or run the examples, install from a clone:

```bash
git clone https://github.com/sourestdeeds/firefly.git
cd firefly
pip install .
```

The fitting itself is performed by [TransitFit](https://github.com/SPEARNET/TransitFit). As the release on PyPI is no longer
maintained, Firefly makes use of a fork of the SPEARNET repository, which includes a correction to how the period and t0
are combined in folded fits ([ADR 0022](adr/0022-joint-folding-ephemeris.md)). This version is included with Firefly as
`firefly.transitfit`, so there is nothing further to install, and any other version of TransitFit on the machine is left as it is
([ADR 0083](adr/0083-install-with-pip.md)).

```{warning}
The `firefly-tess` package on PyPI is the legacy version, and is no longer updated. If it is installed, or if Firefly was installed from
a clone before version 0.71, remove it first with `pip uninstall firefly-tess`, as both are imported as `firefly`.
```

All other dependencies are listed in `pyproject.toml`. These include Iraclis, which is used to reduce Hubble WFC3
observations, and `dace-query`, which is used to download CHEOPS data. Although the distribution is named
`firefly-transitfit`, the package is imported as `firefly`.

## Where files are saved

All output is written to a folder named `firefly` in the current directory. As a fit downloads lightcurves and creates a
large number of files, it is best to work from a directory set aside for this purpose. Data from the exoplanet archives
is cached, and downloaded again once it is more than 7 days old.

```{important}
Do not run fits from the root of the repository. The folder named `firefly` there would be imported in place of the
installed package.
```

## Using multiple cores

By default, a fit uses two fewer cores than the machine has, up to a maximum of 8. This can be changed with `nprocs`.

```python
from firefly import firefly

firefly('wasp43b')               # two fewer cores than the machine has, up to 8
firefly('wasp43b', nprocs=4)     # 4 cores
```

No further setup is required. In particular, a script does not need to be placed within `if __name__ == '__main__':`, and
the number of threads used by the numerical libraries (`OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `OMP_NUM_THREADS` and
`VECLIB_MAXIMUM_THREADS`) is set to 1 for each process, unless the user has already chosen a value.

The one exception is a script which defines its own detrending function. Each process must then import the script to find
the function, so `if __name__ == '__main__':` is still required. The reasons are given in
[ADR 0044](adr/0044-worker-guards.md).

## Checking the installation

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

The first line is the version of Firefly, which may be newer than the one shown here.

## Upgrading from version 0.9

The code was rewritten after version 0.9. The private modules have been replaced, and a small number of functions which
were unused, or no longer worked, were removed.

| Before | Now |
|---|---|
| `from firefly._archive import priors, tess, tess_candidate, gen_tess` | `from firefly import priors, tess, tess_candidate, gen_tess` |
| `from firefly._utils import mast` | `from firefly import mast` |
| `from firefly._plot import oc, oc_fold` | `from firefly import oc, oc_fold` |
| `from firefly._utils import _fits` (manual MAST download) | `from firefly.missions import TessMission`, then `TessMission(...).download()` |
| `discover`, `plot_epoch`, `mw`, `lc_plot`, `clip`, `spearnet_archive_ld_params` | Removed. `discover` always raised `NameError` and `plot_epoch` failed under pandas 3 |
| `main.py`, `run.py`, `runray.py`, `firefly.ipynb` in the top folder | Removed. They can be found in the git history |
| `lightkurve`, `pyastronomy` dependencies | No longer needed |

The structure of the new code is explained in the [design decisions](design-decisions.md), and the differences in
behaviour in [what differs from the pre-rewrite code](legacy-differences.md).
