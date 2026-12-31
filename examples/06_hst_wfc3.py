"""
HST WFC3/IR G141 transits of WASP-43 b: from the planet name to a fit.

mission='hst' finds the G141 visits on MAST, downloads them, reduces them with Iraclis (a dependency of
Firefly, run in this process; ADR 0012, revised 2026-12-13) and fits them with Eq. 29 of Hayes et al.,
arXiv:2103.12139, per visit, dropping the first orbit and the first exposure of each later one (ADR 0032).
The first time Iraclis fetches about 529 MB of calibration files into your home folder with its own
downloader. Each visit is about 200 MB. The downloads and reductions are kept in firefly_runs/data/hst/<planet>/,
outside the run folder, so a second run (a different nlive, say) skips them. Measured, with the earlier
isolated run: 20.8 minutes for the three visits, including the calibration files.

HST curves can also join other missions in one fit (example 07, ADR 0014); here they are fitted on their
own. With three or more visits TransitFit fits in 'folded' mode. Measured: 21.8 minutes at nlive 800.

hst_visits is named so that this run is the one of ADR 0011 and 0012. Without it the automatic choice keeps
the dedicated transit visits only (at most five orbits), which for WASP-43 b are these same three: the two
eight-orbit phase-curve visits (iccza7, iccza9) are left out because Eq. 29 was validated on four-orbit
visits. Name a long visit in hst_visits to use it anyway; a warning says so.

A good result (the same three visits, two sampler runs): a/R* 4.47 to 4.53, inclination about
81, Rp/R* about 0.159. The TransitFit paper's six visits give 4.951, 82.44 and 0.15764 (Table 6);
the difference in a/R* and i is not explained; the paper suggests reasons it did not test (ADR 0011). The fitted detrending coefficients in
the results are q, five per visit in [-1, 1], that map to the model's s, v1, v2, a, b.

Run:  python examples/06_hst_wfc3.py
"""
from _setup import start

VISITS = ['iccz30', 'iccz31', 'iccz32']

if __name__ == '__main__':
    start('06_hst_wfc3')
    from firefly import firefly

    firefly('wasp43b', mission='hst', hst_visits=VISITS, nlive=800)
