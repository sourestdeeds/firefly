"""
Every mission type in one fit: TESS, JWST, HST and your own ground curves, for HAT-P-26 b.

HAT-P-26 b has all four: TESS SPOC 120 s (sector 50), JWST time series (NIRISS/SOSS,
NIRSpec G395H and MIRI; this script uses NIRISS), two HST WFC3/IR G141 visits (programme
14260) and the SPEARNET ground table of A-thano et al., AJ 166, 223 (arXiv:2303.03610). Each
instrument mode and each ground filter is one TransitFit filter, so P, t0, a/R* and the
inclination are shared by all of them and Rp/R* and the limb darkening are per filter. The
HST visits keep their own systematics model (Eq. 29 of Hayes et al., arXiv:2103.12139, five
coefficients per visit), the TESS and JWST curves a polynomial and the ground curves none.

What this is and is not:
  * It is Firefly's own extension (ADR 0014). No published fit of all these data in one
    TransitFit run was found; the SPEARNET papers fit the datasets separately and combine the
    results.
  * HST visits are years from the other data. The ephemeris is shared, so a warning is printed
    if the period prior lets a visit land more than a quarter of a transit from it; read it,
    and read the fold-alignment report after the fit.
  * Step 1 reduces the HST visits with an Iraclis that you installed (see 06 for how, and
    for the time it takes).
  * THE FIRST FULL RUN (0.16, eccentricity free) DID NOT CONVERGE: 167 minutes, nlive 800, 8 processes,
    with the HST visits already reduced. Every per-filter fit was sensible, but the shared geometry came
    out at a/R* 7.1 and an inclination of 82 (a nearly grazing transit) while each filter's own fit gives
    11 to 12 and 87, because the two batches of the folded stage disagreed. With 0.17 and eccentricity
    FIXED at 0 through a pre-written priors file (run B, one run, nested sampling unseeded) it converged to
    a/R* 12.29 (+0.26, -0.15) and i 87.59 (+0.19, -0.13), within about 1 sigma of the paper's; the same with
    the data ephemeris off (run A) did not. THIS SCRIPT LEAVES ECCENTRICITY FREE, which is run C and has not
    been run, so its result is not yet known. Compare with 01 to 07 and with the batch check Firefly prints
    (ADR 0014, ADR 0015, ADR 0016).
  * The ground bands are placeholder boxcars, NOT the real filter transmission, and the limb
    darkening follows them.
  * fit_ttv is refused here (it is TESS only).

Needs the network. Output: firefly/HAT-P-26 b TESS+JWST+EXTERNAL <date>.zip. Run time: not
timed.

Run:  IRACLIS_PYTHON=~/iraclis-env/bin/python python examples/08_every_mission.py
"""
import os
import sys
from pathlib import Path

from _setup import start

DATA = Path(__file__).resolve().parent / 'data' / 'hatp26b_spearnet_all_epochs_decimated.txt'
BANDS = {c: [400 + 100 * i, 500 + 100 * i] for i, c in enumerate('grizRI')}     # placeholders

if __name__ == '__main__':
    start('08_every_mission')
    iraclis = os.environ.get('IRACLIS_PYTHON') or (sys.argv[1] if len(sys.argv) > 1 else None)
    if not iraclis:
        sys.exit('Give the Iraclis interpreter: IRACLIS_PYTHON=... or as the first argument.')
    from firefly import firefly, reduce_hst
    from firefly.missions.external import load_entries

    ground = [dict(
        path=str(DATA), format='mrt', time_system='BJD_TDB', detrended=True,
        columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'),
        filters=BANDS)]
    # reduce_hst writes a json whose file names are relative to it; load_entries resolves them
    hst = load_entries(reduce_hst('hatp26b', iraclis))
    firefly('hatp26b', mission=['tess', 'jwst', 'external'], jwst_instruments=['NIRISS'],
            external_curves=ground + hst, seed=1, nlive=800, nprocs=8)
