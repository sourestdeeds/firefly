"""
CHEOPS only: KELT-11 b, the reference transit of 2020-03-09 from the DACE archive (ADR 0028).

Downloads: the planet's public CHEOPS visits from DACE (14 visits, 13 of them eclipse or phase curve visits that hold no
transit and are cut away; the dace-query package is needed, `pip install dace-query`) and LDTk limb-darkening
data. Needs the network. Output: ~/firefly-examples/09_cheops/firefly_runs/.

One transit of 1,512 points of 30 s remains. What is NOT modelled: the roll-angle trends, the moonlight glint that Benz
et al. (arXiv:2009.11633) removed 101 exposures for, and the stellar granulation (about 200 ppm, correlated over
30 minutes to 4 hours), so the errors will be too small and a/R* and the inclination are weakly constrained by one
transit (the TESS baselines of this planet are not a valid transit either, ADR 0026). For a reference value see Benz
et al., Rp/R* = 0.0463 +- 0.0003, from a model with a Gaussian process.

Not yet run end to end as a fit: the reader and the time system were checked on the real file (the transit is within 3
minutes of the NASA ephemeris), but the first real fit is still to be done (ADR 0031). Run time: not timed.

Run:  python examples/09_cheops.py
"""
from _setup import start

if __name__ == '__main__':
    start('09_cheops')
    from firefly import firefly

    firefly('KELT-11 b', mission='cheops', nlive=800, nprocs=8)
