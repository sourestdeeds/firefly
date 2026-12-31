"""
JWST only: the white-light curves of public time-series observations of WASP-39 b.

Each instrument mode is one TransitFit filter with an approximate boxcar bandpass; P, t0, a/R*
and the inclination are shared and Rp/R* and limb darkening are fitted per filter. Downloads:
the stage 3 `_whtlt.ecsv` products (small) and LDTk limb-darkening data. Needs the network.
Output: firefly_runs/WASP-39 b JWST <date>.zip.

Scope: good for geometry, ephemeris and broadband depth. Not for transmission spectra or
precision depths: the errors are estimated from the scatter, red noise is not modelled and
the `_whtlt` product is an unvetted sum over all wavelengths. Where it is unusable (NIRSpec's detector NRS1)
the curve is summed from the stage 3 spectra instead, which reads some 100 MB for each observation (ADR 0061). Without
jwst_instruments every public observation with a known bandpass is used.

A good result for WASP-39 b: a/R* about 11.4, inclination about 87.8, Rp/R* about 0.145, a
folded panel centred at phase 0, and a fitted jitter that is not pinned at its limits.
Run time: not timed.

Run:  python examples/03_jwst.py
"""
from _setup import start

if __name__ == '__main__':
    start('03_jwst')
    from firefly import firefly

    firefly('wasp39b', mission='jwst', jwst_instruments=['NIRISS'], nlive=800)
