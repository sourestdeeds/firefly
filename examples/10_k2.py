"""
K2 only, experimental: K2-237 b from the Kepler team's PDCSAP long cadence light curves (ADR 0028).

Downloads: the planet's K2 light curve files from MAST (one file per campaign: campaigns 111 and 112) and LDTk limb-darkening
data. Needs the network. Output: ~/firefly-examples/10_k2/firefly_runs/.

**Experimental.** Firefly reads the Kepler team's own K2 product (provenance 'K2' on MAST), and Aigrain et al. 2016 (K2SC,
arXiv:1603.09167) report that the PDC correction alone is not sufficient for K2: residual systematics from the 6-hour
pointing drift remain. K2SFF and EVEREST are better corrected and are not read yet. The run prints that warning. Read
the folded plot and the fitted jitter before trusting a result.

K2-237 b (2.18 d) is the planet of Yang et al. (arXiv:2409.07865, a SPEARNET-group paper that fits its K2 and TESS timings with
its own MCMC): 2 campaigns, 22 transits with data near them. Their K2 curves have a 30 minute cadence, which smears the ingress;
Firefly integrates the model over the exposure with a number of sub-exposures chosen from the transit and the noise (about 15,
Kipping, arXiv:1004.3741) where TransitFit alone would treat each point as an instant. Yang et al. dropped K2 transits with
no ingress or egress; Firefly does not yet.

Not yet run end to end as a fit (ADR 0031); the reader and the time system were checked on a real campaign 111 file (the
transit is 8 minutes from the NASA ephemeris). Run time: not timed.

Run:  python examples/10_k2.py
"""
from _setup import start

if __name__ == '__main__':
    start('10_k2')
    from firefly import firefly

    firefly('K2-237 b', mission='k2', seed=1, nlive=800, nprocs=8)
