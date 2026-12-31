"""
TESS only: WASP-43 b from SPOC 120 s light curves.

Downloads: the TESS light curves from MAST and the exoplanet archives (re-downloaded after
7 days). Needs the network. Output: ~/firefly-examples/01_tess/firefly_runs/.

WASP-43 b has a 0.81 d period, so there are 138 transits in the data. Fitting every one is
slow, so curve_sample keeps a random tenth and seed makes the choice repeatable (the same
as the WASP-43 b report, docs/wasp43b-report.md). nlive: 400 to 800 converged on WASP-39 b;
50 gave wrong-phase fits. Run time: not timed.

Two options that change the geometry priors, both off by default (ADR 0026): inclination_prior='scatter'
narrows the inclination to max(3 x the archive error, 3 degrees), and a_prior_width=0.05 sets the prior on a
to 5% of its value (the default 0.2). In the screening they changed nothing for planets whose transit
constrains the geometry (WASP-43 b is one); they matter for low-signal planets such as WASP-127 b.

Run:  python examples/01_tess.py
"""
from _setup import start

if __name__ == '__main__':
    start('01_tess')
    from firefly import mast, priors, firefly

    mast('wasp43b')                         # the TESS products on MAST
    priors('wasp43b', archive='nasa')       # the priors Firefly would use

    firefly('wasp43b', curve_sample=0.1, seed=43, nlive=800, nprocs=8)

    # firefly() catches exceptions and archives them, so an exit code of 0 proves nothing.
    # After the run:
    #   * the results zip is firefly_runs/folded/WASP-43 b NASA SPOC <date>.zip, and the row of
    #     the fit is appended to firefly_runs/data/spear.csv;
    #   * firefly_runs/plots/folded/WASP-43 b.png: the transit centred at phase 0, a flat baseline
    #     at 1, residuals with no structure;
    #   * firefly_runs/plots/density/WASP-43 b.png: the same points with the residual scatter;
    #   * look in the log for 'Traceback' (python examples/01_tess.py 2>&1 | tee log.txt).
