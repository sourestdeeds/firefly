"""
Your own reduced light curves: ground-based photometry of HAT-P-26 b.

The data are three (filter, epoch) groups of the SPEARNET table of A-thano et al., AJ 166, 223
(arXiv:2303.03610): every 4th row, in the journal's machine-readable format, CC BY 4.0 (see
examples/README.md). They are already detrended and normalised, so `detrended=True` tells
TransitFit not to detrend them again.

An entry needs: the file and its `format` ('csv' or 'mrt'), the `time_system` (only 'BJD_TDB' is
accepted; Firefly will not guess), `columns` naming the time, flux, error, epoch and filter
columns, and the band of each filter. Here the bands are placeholder boxcars in nm, NOT the
real transmission of those filters, and the limb darkening follows them; for real work give each
filter as a profile file, {'profile': 'i.csv', 'unit': 'angstrom'}.

With one curve per filter the fit has too few curves to fold (ADR 0010), so it runs in 'all'
mode and says so. Needs the network for the archive and LDTk. Output:
firefly_runs/HAT-P-26 b EXTERNAL <date>.zip. Run time: not timed.

Run:  python examples/05_external_ground.py
"""
from pathlib import Path

from _setup import start

DATA = Path(__file__).resolve().parent / 'data' / 'hatp26b_spearnet_sample.txt'

if __name__ == '__main__':
    start('05_external_ground')
    from firefly import firefly

    curves = [dict(
        path=str(DATA), format='mrt', time_system='BJD_TDB', detrended=True,
        columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
        filters={'i': [700, 800], 'R': [600, 700], 'I': [800, 900]})]       # placeholders
    firefly('hatp26b', mission='external', external_curves=curves, seed=1, nlive=400)
