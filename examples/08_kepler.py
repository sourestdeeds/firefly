"""
Kepler only: TrES-2 b from the Kepler team's PDCSAP long cadence light curves (ADR 0028).

Downloads: the planet's Kepler light curve files from MAST (one tar of every quarter, a few tens of MB) and
LDTk limb-darkening data. Needs the network. Output: ~/firefly-examples/08_kepler/firefly/.

TrES-2 b has a 2.47 d period, so Kepler saw about 600 transits: curve_sample keeps a random tenth and seed makes
the choice repeatable. Fisher information on the real Kepler-7 b time stamps says about 60 curves give a/R* to
about 0.7% (ADR 0028); fitting all of them is hours. The 30 minute points are modelled as integrated over their
exposure with a number of sub-exposures chosen from the transit and the noise (Kipping, arXiv:1004.3741): about 41
for TrES-2 b, so each model is dearer than for TESS. kepler_cadence='short' (1 minute, only the quarters that
have it) needs no smearing. K2 works the same way with mission='k2' but is experimental (the Kepler team's PDC
product is not sufficient for K2, Aigrain et al. 2016) and no example is given.

Not yet run end to end as a fit: the pieces were checked on real MAST files and the time system against the NASA
ephemeris (tests/test_kepler.py), but the first real fit is still to be done (ADR 0031). Read the folded plot and
the fitted jitter before trusting it. Run time: not timed.

Run:  python examples/08_kepler.py
"""
from _setup import start

if __name__ == '__main__':
    start('08_kepler')
    from firefly import firefly

    firefly('TrES-2 b', mission='kepler', curve_sample=0.1, seed=1, nlive=800, nprocs=8)
