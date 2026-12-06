"""
All of Firefly's plots. Importing this applies the plot style.
"""
from . import style  # noqa: F401  (first: sets the style)
from .density import DensityData, density_scatter
from .timing import find_epoch_no, make_epoch_converter, oc, oc_fold
