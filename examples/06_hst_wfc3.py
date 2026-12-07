"""
HST WFC3/IR G141 transits of WASP-43 b: from the planet name to a fit.

Step 1, reduce_hst: finds the G141 visits on MAST, downloads them, and reduces them with an
Iraclis that YOU installed (Firefly never imports it; ADR 0012). Install it in its own
environment (it ran on Python 3.12):

    python3.12 -m venv ~/iraclis-env && ~/iraclis-env/bin/pip install iraclis
    export IRACLIS_PYTHON=~/iraclis-env/bin/python

Firefly fetches the 529 MB of calibration files Iraclis needs over verified TLS into
~/.cache/firefly/iraclis (once) and runs Iraclis with the network closed, because Iraclis'
own downloader turns certificate checking off. Each visit is about 200 MB and 5 minutes.
Measured: 20.8 minutes for the three visits, including the calibration files.

Step 2, the fit: systematics='wfc3' (written into the json) fits Eq. 29 of Hayes et al.,
arXiv:2103.12139, per visit and drops the first orbit and the first exposure of each later one.
HST curves can also join other missions in one fit (example 08, ADR 0014); here they are fitted
on their own. With three or more visits TransitFit fits in 'folded' mode. Measured: 21.8 minutes at nlive 800.

visits is named because the automatic choice for WASP-43 b also adds two long phase-curve
visits (iccza7, iccza9) that Eq. 29 was not validated on. Drop `visits` to let Firefly choose.

A good result (the same three visits, two sampler runs): a/R* 4.47 to 4.53, inclination about
81, Rp/R* about 0.159. The TransitFit paper's six visits give 4.951, 82.44 and 0.15764 (Table 6);
the difference in a/R* and i is not explained; the paper suggests reasons it did not test (ADR 0011). The fitted detrending coefficients in
the results are q, five per visit in [-1, 1], that map to the model's s, v1, v2, a, b.

Run:  IRACLIS_PYTHON=~/iraclis-env/bin/python python examples/06_hst_wfc3.py
"""
import os
import sys

from _setup import start

VISITS = ['iccz30', 'iccz31', 'iccz32']

if __name__ == '__main__':
    start('06_hst_wfc3')
    iraclis = os.environ.get('IRACLIS_PYTHON') or (sys.argv[1] if len(sys.argv) > 1 else None)
    if not iraclis:
        sys.exit('Give the Iraclis interpreter: IRACLIS_PYTHON=... or as the first argument.')
    from firefly import firefly, reduce_hst

    path = reduce_hst('wasp43b', iraclis, visits=VISITS)    # the external_curves json
    firefly('wasp43b', mission='external', external_curves=path, nlive=800)
