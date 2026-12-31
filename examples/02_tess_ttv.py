"""
TESS only, with a mid-time per transit (transit timing variations), then the O-C plots.

fit_ttv is refused in multi-mission fits, so it is TESS only. It fits one t0 per curve and
takes its priors from the SPEARNET archive. Output: firefly_runs/ttv/folded/<planet> ... .zip.
Needs the network. Run time: not timed. Read the O-C plot with care: the fitted times are
only as good as the curves, and a few transits give a periodogram with nothing in it.

Run:  python examples/02_tess_ttv.py
"""
from _setup import start

if __name__ == '__main__':
    start('02_tess_ttv')
    from firefly import firefly, oc, oc_fold

    firefly('wasp43b', fit_ttv=True, curve_sample=0.1, seed=43, nlive=800, nprocs=8)

    # The zip holds output_parameters/Complete_results.csv with one t0 per epoch. Unzip it,
    # then give oc() a reference mid-time and its error (days), and oc_fold() also the period
    # and the planet name, which it uses to read data_paths.csv:
    #
    #   oc(t0, t0_err, file='.../Complete_results.csv', exoplanet='WASP-43 b')
    #   oc_fold(t0, t0_err, P, file='.../Complete_results.csv', exoplanet='WASP-43 b')
    #
    # The reference t0, t0_err and P are the values you want the times compared with, for
    # example a published linear ephemeris. Firefly does not choose them for you.
