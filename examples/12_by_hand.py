"""
The stages of a fit one at a time, by hand: WASP-43 b with TESS, from the archive to the density plot (docs/guide/by-hand.md).

firefly('wasp43b') does all of this and more: it checks the result and gives a verdict on it. Take this script instead to look at, or change, what goes from one stage to the next. Each stage is a
function that hands its result to the next, and leaves a file in firefly_runs/WASP-43 b/, so that they can also be run one after another in a notebook.

Downloads: the TESS light curves from MAST, the exoplanet archives and the stellar models for the limb darkening. Needs the network. Output: ~/firefly-examples/12_by_hand/firefly_runs/WASP-43 b/.

Run:  python examples/12_by_hand.py
"""
from _setup import start

PLANET = 'WASP-43 b'                # the name as the archive writes it: nothing is matched here
FOLDER = f'firefly_runs/{PLANET}'
PRIORS = f'{FOLDER}/{PLANET} Priors.csv'
TRANSITS = 8                        # fitted here, of some 140: enough to see how it works


def make_priors():
    """1. The star, the ephemeris and a table of the priors, from the NASA archive."""
    import os

    from pandas import read_csv

    from firefly import priors
    from firefly.prior.archive import catalog
    os.makedirs(FOLDER, exist_ok=True)
    catalog.load()
    if os.path.exists(PRIORS):
        os.remove(PRIORS)                                           # of an earlier run: priors() keeps a file that is there
    host_T, host_z, host_r, host_logg, t0, P, t14, *_ = priors(PLANET, archive='nasa', user=False, save=True, fit_eccentricity=None, transit_only=True)
    table = read_csv(PRIORS)
    print(table.to_string(index=False))
    return dict(host_T=host_T, host_z=host_z, host_r=host_r, host_logg=host_logg), t0, P, t14, table


def download():
    """2. The light curves: one file for each sector, and the filter they were taken in."""
    from firefly.missions import FilterSet, TessMission
    filters = FilterSet()
    files = list(TessMission(PLANET, FOLDER, cadence=120).fetch(filters))
    return files, filters


def cut(files, t0, P, t14):
    """3. One file for each transit, divided by its median. `window_phase` leaves out the secondary eclipse."""
    from firefly.curves import CurveSet
    curves = CurveSet(t0, P, t14, cutoff=0.25, window=12, window_phase=0.15)
    for filter_idx, path in files:
        curves.split(path, filter_idx, normalised=True)
    print(f'{len(curves)} transits. {curves.cut_summary()}')
    return curves


def look(curves, t0, P, host, table):
    """4. Is the transit there, and when? Its depth at the predicted times, and an ephemeris from the transits themselves."""
    from pandas import read_csv

    from firefly.analysis import preflight
    from firefly.analysis.ephemeris import data_ephemeris, shape_from_priors
    shape = shape_from_priors(table, host['host_r'][0])
    seen = preflight.measure(preflight.read_curves(curves.paths), t0, P, *shape)
    print(f"The transit is {seen['depth']:.3f} +- {seen['error']:.3f} times as deep as the archive says, with an S/N of {seen['snr']:.0f}.")
    read = [(path, *read_csv(path)[['Time', 'Flux', 'Flux_err']].to_numpy().T, True) for path in curves.paths]
    measured = data_ephemeris(read, t0, P, curves.t14, *shape)
    if not measured.ok:
        print(f'The transits give no ephemeris: {measured.reason}')
        return None
    print(f'From the transits: P = {measured.fit.P:.7f} +- {measured.fit.P_error:.1e} d, t0 = {measured.fit.T0:.5f} +- {measured.fit.T0_error:.1e}')
    return measured.fit


def edit_priors(table, ephemeris):
    """5. Whatever is to be changed in the priors. Here P and t0 get the ephemeris of the transits, with five times its errors as widths, as firefly() does."""
    if ephemeris is not None:
        table.loc[table.Parameter == 'P', ['Distribution', 'Input_A', 'Input_B']] = ['gaussian', ephemeris.P, 5 * ephemeris.P_error]
        table.loc[table.Parameter == 't0', ['Distribution', 'Input_A', 'Input_B']] = ['gaussian', ephemeris.T0, 5 * ephemeris.T0_error]
    # table.loc[table.Parameter == 'inc', 'Input_B'] = 3.          # for example, a narrower prior on the inclination
    table.to_csv(PRIORS, index=False)


def write_inputs(curves, filters):
    """6. The other two files that TransitFit reads: which curve is which, and the filters."""
    from pandas import DataFrame
    step = len(curves) // TRANSITS
    curves.curves = curves.curves[::step][:TRANSITS]                # spread over the sectors
    curves.write_data_paths(f'{FOLDER}/data_paths.csv')
    DataFrame(filters.rows, columns=['filter_idx', 'low_wl', 'high_wl']).to_csv(f'{FOLDER}/filters.csv', index=False)


def fit(curves, host):
    """7. TransitFit. Every setting here is one of its own."""
    import os

    from firefly.transitfit import run_retrieval
    limit = 1000 / curves.median_level()                            # 1000 e-/s, as a fraction of the flux of the star
    os.makedirs('firefly_runs/data/ldtk', exist_ok=True)
    run_retrieval(f'{FOLDER}/data_paths.csv', PRIORS, f'{FOLDER}/filters.csv', **host, cadence=2, fitting_mode='folded',
                  ld_fit_method='coupled', limb_darkening_model='quadratic', ldtk_cache='firefly_runs/data/ldtk',
                  detrending_list=[['nth order', 2]], detrending_limits=[[-limit, limit]], normalise_limits=[0.95, 1.05],
                  nlive=800, dynesty_sample='rslice', slices=10, n_procs=4, plot=True,
                  results_output_folder=f'{FOLDER}/output_parameters', final_lightcurve_folder=f'{FOLDER}/fitted_lightcurves', plot_folder=f'{FOLDER}/plots')


def results(curves):
    """8. The values, and Firefly's density plot of the folded transits."""
    from pandas import read_csv

    from firefly.plotting.density import density_scatter
    table = read_csv(f'{FOLDER}/output_parameters/Complete_results.csv')
    print(table[table.Parameter.isin(['P', 't0', 'a/r*', 'inc', 'rp/r*'])][['Parameter', 'Best', 'Error']].to_string(index=False))
    P = float(table.loc[table.Parameter == 'P', 'Best'].iloc[0])
    density_scatter(PLANET, len(curves), P, 120)
    print(f'The plot is {FOLDER}/{PLANET} density.png')


if __name__ == '__main__':
    start('12_by_hand')
    host, t0, P, t14, table = make_priors()
    files, filters = download()
    curves = cut(files, t0, P, t14)
    ephemeris = look(curves, t0, P, host, table)
    edit_priors(table, ephemeris)
    write_inputs(curves, filters)
    fit(curves, host)
    results(curves)
