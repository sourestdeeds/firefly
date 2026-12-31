"""
The model line of the density plot. The curves of a real fit (tests/fixtures/wfc3_fit: WASP-43 b,
three WFC3 visits, our own TransitFit 4.3.0 run of 2026-12-07) hold the model only at the data
phases, which leave the occultation gaps and most of the ingress and egress empty.
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.plotting.density import DensityData
from firefly.results import MODEL_POINTS, read_fitted_lc, read_model_curve

FIX = Path(__file__).parent / 'fixtures' / 'wfc3_fit'
P = 0.8134751838223923


@pytest.fixture
def run(tmp_path, monkeypatch):
    shutil.copytree(FIX / 'firefly', tmp_path / 'firefly_runs')
    monkeypatch.chdir(tmp_path)
    return tmp_path


def fitted():
    x, y, yerr, fit_x, fit_y = read_fitted_lc('WASP-43 b', 3)
    return fit_x, fit_y


def test_the_rebuilt_model_is_the_one_in_the_fitted_curves(run):
    x, y = fitted()
    grid, model = read_model_curve('WASP-43 b', 0, x, y)
    assert len(grid) == MODEL_POINTS and grid.min() == x.min() and grid.max() == x.max()
    # the grid contains the data phases' values: interpolating the fine grid recovers them
    assert np.abs(np.interp(x, grid, model) - y).max() < 2e-4
    assert model.min() < 0.9742 and model.max() == 1.


def test_it_draws_the_ingress_that_no_exposure_sampled(run):
    x, y = fitted()
    grid, model = read_model_curve('WASP-43 b', 0, x, y)
    data_in_transit = x[y < 1 - 1e-6]
    model_in_transit = grid[model < 1 - 1e-6]
    # the fine model dips well before the first exposure that is in transit
    assert model_in_transit.min() < data_in_transit.min() - 0.005
    assert model_in_transit.max() > data_in_transit.max() + 0.005
    # and no straight line joins the points: in the gap the data phases leave, the curve
    # follows the transit, which a chord would miss by far more than the scatter
    gap = (grid > data_in_transit.min() - 0.005) & (grid < data_in_transit.min())
    chord = np.interp(grid[gap], [x[x < data_in_transit.min()].max(), data_in_transit.min()],
                      [1., y[x == data_in_transit.min()][0]])
    assert np.abs(chord - model[gap]).max() > 1e-3


def test_density_data_uses_the_fine_model_and_keeps_the_residuals(run):
    d = DensityData('WASP-43 b', 3, P, 112)
    assert len(d.model_x) == MODEL_POINTS and len(d.fit_x) < 200
    # the residuals and the depth still come from the model at the data
    assert np.isclose(d.diff.std(), d.mad)
    assert np.isclose(d.obs_depth, 1 - d.fit_y.min())


def test_a_model_that_is_not_the_fitted_one_is_not_drawn(run):
    x, y = fitted()
    assert read_model_curve('WASP-43 b', 0, x, y + 1e-3) is None
    assert read_model_curve('WASP-43 b', 0, x, y + 2e-6) is not None


def test_a_fit_it_cannot_rebuild_falls_back_to_the_data_phases(run):
    path = run / 'firefly_runs' / 'WASP-43 b' / 'output_parameters' / 'summary_output.csv'
    table = pd.read_csv(path)
    table[table['Parameter'] != 'u1'].to_csv(path, index=False)     # not a quadratic fit
    x, y = fitted()
    assert read_model_curve('WASP-43 b', 0, x, y) is None
    d = DensityData('WASP-43 b', 3, P, 112)
    assert np.array_equal(d.model_x, d.fit_x) and np.array_equal(d.model_y, d.fit_y)
    assert read_model_curve('nowhere', 0, x, y) is None


def test_the_filter_picks_its_own_depth(run):
    path = run / 'firefly_runs' / 'WASP-43 b' / 'output_parameters' / 'summary_output.csv'
    table = pd.read_csv(path, dtype=str)
    other = table[table['Parameter'] == 'rp/r*'].assign(Filter='1', Best='0.2')
    pd.concat([table, other]).to_csv(path, index=False)
    x, y = fitted()
    assert read_model_curve('WASP-43 b', 0, x, y) is not None
    assert read_model_curve('WASP-43 b', 1, x, y) is None    # the other depth is not this curve


# ---- colours and binning (ADR 0013)

from firefly.utils.binning import bin_curve
from firefly.plotting.density import BIN_MINUTES, DENSITY_MIN_POINTS, density_scatter


def test_a_few_points_are_coloured_by_epoch_with_a_legend(run):
    d = DensityData('WASP-43 b', 3, P, 112)
    assert d.cadences < DENSITY_MIN_POINTS and d.colour_by == 'epoch'
    assert [h.get_label() for h in d.legend] == ['epoch 0', 'epoch 1', 'epoch 2']
    assert len(d.colour['c']) == len(d.x)
    # points keep their phase order, and each error bar belongs to its point
    assert (np.diff(d.x) >= 0).all()
    x, y, yerr, fx, fy, epoch = read_fitted_lc('WASP-43 b', 3, with_epoch=True)
    assert np.array_equal(d.yerr, yerr) and np.array_equal(d.y, y)
    assert set(epoch) == {0, 1, 2}


def test_many_points_keep_the_density_colours_and_pair_errors_with_points(run, monkeypatch):
    import firefly.plotting.density as density
    monkeypatch.setattr(density, 'DENSITY_MIN_POINTS', 10)
    d = DensityData('WASP-43 b', 3, P, 112)
    assert d.colour_by == 'density' and d.legend == [] and d.colour['c'] is d.z and d.colour['alpha'] is d.fade
    # sorted by density, so the errors must have been sorted with the points: rebuild the
    # pairing from the data
    x, y, yerr, *_ = read_fitted_lc('WASP-43 b', 3)
    lookup = {(a, b): e for a, b, e in zip(x, y, yerr)}
    assert all(lookup[(a, b)] == e for a, b, e in zip(d.x, d.y, d.yerr))


def test_the_binning_width_is_fixed_whatever_the_cadence(run):
    a = DensityData('WASP-43 b', 3, P, 112)
    b = DensityData('WASP-43 b', 3, P, 600)
    assert a.madbin == b.madbin and a.beta == b.beta
    width = BIN_MINUTES / (P * 24 * 60)
    assert np.diff(a.binned_phase).min() >= width * 0.999


def test_bins_are_weighted_means_and_empty_bins_are_dropped():
    phase = np.array([0.0, 0.001, 0.0035, 0.0105])
    flux = np.array([1., 3., 5., 7.])
    err = np.array([1., 1., 1., 0.5])
    centre, f, r, n = bin_curve(phase, flux, flux - 1, err, 0.002)
    assert n.tolist() == [2, 1, 1] and np.allclose(centre, [0.001, 0.003, 0.011])
    assert np.allclose(f, [2., 5., 7.]) and np.allclose(r, f - 1)
    # weights are 1/error^2: the second point pulls harder than the first
    assert np.isclose(bin_curve(phase[:2], flux[:2], flux[:2], np.array([1., .5]), 0.01)[1][0],
                      (1 + 3 * 4) / 5)


def test_beta_is_one_for_white_noise_and_large_for_correlated_noise():
    import firefly.plotting.density as density
    rng = np.random.default_rng(3)
    for noise, low, high in ((rng.normal(0, 1e-4, 6000), 0.8, 1.25),
                             (np.repeat(rng.normal(0, 1e-4, 60), 100), 3., None)):
        phase = np.linspace(-0.1, 0.1, 6000)
        err = np.full(6000, 1e-4)
        _, _, r, n = bin_curve(phase, noise, noise, err, BIN_MINUTES / (P * 1440))
        beta = r.std() / (noise.std() / np.sqrt(n.mean()) * np.sqrt(len(n) / (len(n) - 1)))
        assert beta > low and (high is None or beta < high)


def test_the_figures_are_written_in_both_colourings(run, monkeypatch):
    import firefly.plotting.density as density
    for threshold in (1000, 10):
        monkeypatch.setattr(density, 'DENSITY_MIN_POINTS', threshold)
        density_scatter('WASP-43 b', 3, P, 112, suffix=f' {threshold}')
    for name in ('density', 'density noerr', 'density noresiderr', 'density noresid'):
        for threshold in (1000, 10):
            assert (run / 'firefly_runs' / 'WASP-43 b' / f'WASP-43 b {name} {threshold}.png').exists()
    assert not list((run / 'firefly_runs' / 'WASP-43 b').glob('*system*'))     # the system figure was dropped (ADR 0036)


def test_beta_is_the_binned_scatter_over_the_white_noise_expectation(run):
    d = DensityData('WASP-43 b', 3, P, 112)
    x, y, yerr, fx, fy = read_fitted_lc('WASP-43 b', 3)
    _, _, r, n = bin_curve(x, y, y - fy, yerr, BIN_MINUTES / (P * 1440))
    m = len(n)
    assert np.isclose(d.beta, r.std() / (d.mad / np.sqrt(n.mean()) * np.sqrt(m / (m - 1))))
    assert np.isclose(d.beta, 3.05, atol=0.01)      # this fit's residuals are correlated


def test_saving_a_figure_closes_it(tmp_path):
    """Four figures per filter, nine filters: leaving them open reached matplotlib's 'more than 20 figures'
    warning in the all-missions run."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from firefly.plotting import density
    plt.close('all')

    class Plain:
        legend = None
    for i in range(25):
        fig, ax = density._curve_layout()
        density._label_and_save(fig, ax, tmp_path / f'{i}.png', Plain())
    assert plt.get_fignums() == []


def test_the_transit_is_in_the_middle_when_the_data_are_mostly_on_one_side(run, monkeypatch):
    from matplotlib.figure import Figure
    for path in Path('firefly_runs/WASP-43 b/fitted_lightcurves').glob('*_detrended.csv'):
        table = pd.read_csv(path)
        table[table['Phase'] < 0.03].to_csv(path, index=False)
    x = read_fitted_lc('WASP-43 b', 3)[0]
    assert abs(x.min()) > 1.5 * x.max()
    seen = []
    monkeypatch.setattr(Figure, 'savefig', lambda fig, path, **k: seen.append([ax.get_xlim() for ax in fig.axes if ax.get_xlabel() == 'Phase' or ax.get_ylabel() == 'Normalised Flux']))
    density_scatter('WASP-43 b', 3, P, 112)
    assert [len(panels) for panels in seen] == [2, 2, 1, 1]
    for low, high in (limits for panels in seen for limits in panels):
        assert low == -high and np.abs(x).max() < high < 1.1 * np.abs(x).max()


# ---- points fade away from the dense ones (ADR 0013, amended 2026-12-24)

def test_a_point_is_as_opaque_as_it_is_dense_and_its_error_bar_fades_with_it(run, monkeypatch):
    import firefly.plotting.density as density
    from matplotlib import pyplot as plt
    monkeypatch.setattr(density, 'DENSITY_MIN_POINTS', 10)
    d = DensityData('WASP-43 b', 3, P, 112)
    share = d.z / d.z.max()
    assert d.fade.max() == 1 and d.fade.min() >= density.FAINTEST == 0.05 and np.allclose(d.fade[share > 0.05], share[share > 0.05])
    _, ax = plt.subplots()
    density._error_bars(ax, d, d.diff)
    bars, = ax.collections
    assert np.allclose(bars.get_colors()[:, 3], density.BAR * d.fade)
    ends = np.array([s[:, 1] for s in bars.get_segments()])
    assert np.allclose(ends[:, 0], d.diff - d.yerr) and np.allclose(ends[:, 1], d.diff + d.yerr)
    plt.close('all')


def test_a_few_points_do_not_fade(run, tmp_path):
    from firefly.plotting import density
    d = DensityData('WASP-43 b', 3, P, 112)
    assert 'alpha' not in d.colour and len(set(d.fade)) == 1
    for draw in (density._with_errorbars, density._without_errorbars, density._without_residuals, density._without_residuals_or_errorbars):
        draw(d, tmp_path / 'x.png')
        assert (tmp_path / 'x.png').stat().st_size > 20000
        (tmp_path / 'x.png').unlink()
