"""
TESS and JWST in one TransitFit run: WASP-39 b.

This joint fit is Firefly's own extension for TransitFit: the SPEARNET WASP-43 b paper (A-thano et al.,
arXiv:2604.05907) fitted TESS and JWST separately and combined the results. A joint fit of TESS, JWST, ground
curves and radial velocities with shared orbital parameters was published with another code (Carter et al.,
arXiv:2407.13893). Each mission is at least one filter, so the shared P, t0, a/R* and inclination
are set by both and Rp/R* and limb darkening are per filter.

The ephemeris prior is narrowed to the archive uncertainty and t0 is moved to the epoch nearest
the data (the TESS-style prior drifts by hours over a multi-year baseline). Visits years apart
need an ephemeris that something in the fit measures; ADR 0010 explains the check afterwards.
Output: firefly_runs/WASP-39 b TESS+JWST <date>.zip, with the density plots per filter in
firefly_runs/plots/density/ (missions are never pooled: their scatter and cadence differ by 10x).

For all three modes (TESS, JWST, joint) at the same nlive, the parameters agree with each other
(README, "JWST"). Run time: not timed. Needs the network.

Run:  python examples/04_tess_jwst_joint.py
"""
from _setup import start

if __name__ == '__main__':
    start('04_tess_jwst_joint')
    from firefly import firefly

    firefly('wasp39b', mission=['tess', 'jwst'], jwst_instruments=['NIRISS'], nlive=800)
