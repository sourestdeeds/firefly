"""
SPEARNET: its archive of results, and its published ground-based light curves.

SPEARNET is the collaboration around TransitFit (Hayes et al., arXiv:2103.12139). It enters
Firefly in two ways, and this script shows both:

1. The SPEARNET archive: planets fitted by SPEARNET, with each parameter's error, shipped with
   Firefly (about 500 planets, firefly/data/spear.csv; WASP-43 b is in it, HAT-P-26 b is not).
   archive='spearnet' reads priors from it, with the period fixed at the archive value in the
   priors file (a multi-mission or external fit then narrows P from NASA's uncertainty
   instead, `_constrain_period`), and fit_ttv=True always uses it (example 02).
2. The SPEARNET ground curves: the machine-readable table of A-thano et al., AJ 166, 223
   (arXiv:2303.03610), 13 nights of HAT-P-26 b in 2015 to 2022. They are already detrended
   and normalised, in BJD_TDB. The file here is every 8th row, so it is small; CC BY 4.0
   (examples/README.md). The full table is at the journal (docs/roadmap.md).

The 13 curves fall in six filters, only R with 4 or more, so the mode rule of ADR 0010 folds
(some filter has 3 or more curves). The bands are placeholder boxcars in nm, NOT the real
transmission of those filters, and the limb darkening follows them; use profile files for
real work. Needs the network for the archives and LDTk. Output: firefly/HAT-P-26 b EXTERNAL
<date>.zip. Run time: not timed.

Run:  python examples/07_spearnet.py
"""
from pathlib import Path

from _setup import start

DATA = Path(__file__).resolve().parent / 'data' / 'hatp26b_spearnet_all_epochs_decimated.txt'
BANDS = {c: [400 + 100 * i, 500 + 100 * i] for i, c in enumerate('grizRI')}     # placeholders

if __name__ == '__main__':
    start('07_spearnet')
    from firefly import firefly, priors

    priors('wasp43b', archive='spearnet')       # 1. the SPEARNET archive's values
    priors('wasp43b', archive='nasa')           #    against the NASA Exoplanet Archive's

    curves = [dict(                             # 2. the SPEARNET ground curves
        path=str(DATA), format='mrt', time_system='BJD_TDB', detrended=True,
        columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
        filters=BANDS)]
    firefly('hatp26b', mission='external', external_curves=curves, seed=1, nlive=800)
