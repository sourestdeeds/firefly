"""ADR 0076: every filter of a joint fit in one plot, by density and by mission."""
import types

import batman
import numpy as np
import pandas as pd
import pytest

from firefly import retrieval
from firefly.config import FitConfig
from firefly.plotting import combined
from firefly.plotting.combined import CombinedData, OneFilter, average, times_expected
from firefly.retrieval import Retrieval

P = 4.


def model(phase, k, u):
    t = batman.TransitParams()
    t.t0, t.per, t.rp, t.a, t.inc, t.ecc, t.w, t.u, t.limb_dark = 0., P, k, 11., 88., 0., 90., list(u), 'quadratic'
    return batman.TransitModel(t, np.ascontiguousarray(phase) * P).light_curve(t)


def one(index, mission, k=0.1, u=(0.3, 0.2), noise=0., n=600, reach=0.04, late=0., seed=0):
    '''A filter whose data have a transit `late` days after its model.'''
    phase, grid = np.linspace(-reach, reach, n), np.linspace(-reach, reach, 3000)
    flux = model(phase - late / P, k, u) + np.random.default_rng(seed + index).normal(0, noise, n)
    return OneFilter(index, f'filter {index}', mission, phase, flux, model(phase, k, u), grid, model(grid, k, u))


def test_filters_of_different_depth_get_one_and_noise_free_data_give_the_model():
    d = CombinedData('X b', [one(0, 'TESS', 0.10, noise=1e-9), one(1, 'JWST', 0.12, (0.1, 0.1), noise=1e-9)], P)
    dips = [float(np.mean(1 - np.interp(d.model_x, f.grid, f.line, 1., 1.)) * f.scale) for f in d.filters]
    assert dips[0] == pytest.approx(dips[1], abs=1e-9) and dips[0] == pytest.approx(np.mean(1 - d.model_y), rel=1e-6)
    assert d.filters[0].scale > 1 > d.filters[1].scale and np.abs(d.diff).max() < 1e-7
    assert np.abs(d.binned_flux - np.interp(d.binned_phase, d.model_x, d.model_y)).max() < 4e-4            # what is left is the limb darkening, which differs
    noisy = CombinedData('X b', [one(0, 'TESS', 0.10, noise=1e-3), one(1, 'JWST', 0.14, noise=1e-3)], P)
    assert [np.std(noisy.diff[noisy.mission == m]) / np.std(f.flux - f.model) for m, f in zip(('TESS', 'JWST'), noisy.filters)] == pytest.approx([f.scale for f in noisy.filters])
    ingress = d.t1 * P * 24
    assert -1.8 < ingress < -1.2 and d.t4 == pytest.approx(-d.t1, abs=1e-4)


def test_a_filter_weighs_by_its_own_scatter_and_depth():
    quiet, loud = one(0, 'JWST', noise=1e-4), one(1, 'TESS', noise=1e-3, n=6000)
    d = CombinedData('X b', [loud, quiet], P)
    share = dict(zip([f.mission for f in d.filters], d.share))
    assert share['JWST'] == pytest.approx(100 / 110, abs=0.02) and list(d.missions()) == ['JWST', 'TESS'] and sum(share.values()) == pytest.approx(1)
    assert sum(s for s, _ in d.missions().values()) == pytest.approx(1) and d.weight.sum() == pytest.approx(sum(len(f.phase) * f.weight for f in d.filters))
    both = CombinedData('X b', [loud, quiet, one(2, 'TESS', noise=1e-3, n=6000)], P).missions()
    assert both['TESS'][0] == pytest.approx(200 / 1200, abs=0.03) and both['TESS'][1].sum() == 12000
    deep, shallow = CombinedData('X b', [one(0, 'JWST', k=0.14, noise=1e-3), one(1, 'TESS', k=0.07, noise=1e-3)], P).share
    assert deep / shallow == pytest.approx(16, rel=0.2)                      # the same noise says four times less of a dip that is four times shallower


def test_white_noise_gives_what_is_expected_and_a_filter_that_is_late_does_not():
    good = [CombinedData('X b', [one(0, 'TESS', noise=5e-4, seed=s), one(1, 'JWST', noise=5e-4, seed=s)], P) for s in range(20)]
    assert np.mean([d.ratio for d in good]) == pytest.approx(1, abs=0.05) and np.mean([d.madbin / d.expected for d in good]) == pytest.approx(1, abs=0.05)
    quarter = 0.25 * 0.1 / 11 / np.pi * P                                       # of the time from first to second contact
    for noise, least in ((1.3e-4, 8), (5e-4, 2.5)):                              # as JWST's, and as bright stars' from TESS: how well it shows depends on the noise
        assert CombinedData('X b', [one(0, 'TESS', noise=noise), one(1, 'JWST', noise=noise, late=quarter)], P).ratio > least
    little = CombinedData('X b', [one(0, 'TESS', noise=5e-3, late=quarter), one(1, 'JWST', noise=5e-4)], P)
    assert little.share[0] < 0.02 and little.ratio < 1.3 and combined.percent(0.004) == '<1%' and combined.percent(0.726) == '73%'


def test_the_average_is_weighted_and_has_a_bin_at_the_middle_of_the_transit():
    phase, (value,), error, n = average(np.array([-0.01, 0.01, 0.1]), (np.array([1., 4., 7.]),), np.array([1., 3., 4.]), 0.1)
    assert value == pytest.approx([3.25, 7]) and error == pytest.approx([0.5, 0.5]) and list(n) == [2, 1] and phase == pytest.approx([0.005, 0.1])
    assert times_expected(np.array([1., -2.]), np.array([1., 1.])) == pytest.approx(2.5 ** 0.5)


def test_the_axis_follows_the_data_that_carry_the_weight():
    d = CombinedData('X b', [one(0, 'JWST', noise=1e-4), one(1, 'EXTERNAL', noise=2e-2, n=2000, reach=0.2)], P)
    deep = 1 - d.model_y.min()
    assert d.high - 1 == pytest.approx(0.4 * deep) and 1 - d.low == pytest.approx(1.4 * deep) and 0.03 < d.half < 0.05
    assert d.outside == np.sum(~d.shown) > 1000 and d.shown[d.weight == d.weight.max()].mean() > 0.95
    z = d.density()
    crowd = CombinedData('X b', [one(0, 'JWST', noise=1e-3, n=300, reach=0.02), one(1, 'TESS', noise=4e-3, n=9000)], P)          # 30 times the points, each with a 16th of the weight
    alone, weighted = np.abs(crowd.x[crowd.shown]) > 0.022, crowd.density()
    crowd.weight = np.ones(len(crowd.x))
    assert weighted[alone].mean() / weighted[~alone].mean() < 0.9 * crowd.density()[alone].mean() / crowd.density()[~alone].mean()          # where TESS is alone there is less to see
    assert len(z) == d.shown.sum() and z.max() == 1 and z[d.weight[d.shown] < d.weight.max()].mean() < 0.3 * z[d.weight[d.shown] == d.weight.max()].mean()


@pytest.mark.parametrize('filters', [[one(0, 'TESS', noise=1e-4)], [one(0, 'TESS', noise=1e-4), one(1, 'JWST', k=0., noise=1e-4)]])
def test_fewer_than_two_transits_give_no_plot(filters, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert combined.combined_plots('X b', filters, P) is None and not list(tmp_path.rglob('*'))


def run(tmp_path, monkeypatch, filters):
    '''combined_plot of a run whose filters are `filters`, with their curves on the disk in name only.'''
    monkeypatch.chdir(tmp_path)
    folder = tmp_path / 'firefly_runs' / 'X b' / 'fitted_lightcurves'
    folder.mkdir(parents=True)
    (tmp_path / 'firefly_runs' / 'plots' / 'density').mkdir(parents=True)
    for i in range(len(filters)):
        for e in (3 * i, 3 * i + 1):
            (folder / f't0_f{i}_e{e}_detrended.csv').write_text('')
    asked = []

    def read(planet, i, epochs, label, mission):
        asked.append((planet, i, epochs, label, mission))
        if isinstance(filters[i], Exception):
            raise filters[i]
        return filters[i]
    monkeypatch.setattr(retrieval.output, 'read_filter', read)
    monkeypatch.setattr(combined, 'system_info', lambda *a: None)
    config = FitConfig(mission=['tess', 'jwst'])
    config.resolve()
    r = Retrieval('X b', config)
    monkeypatch.setattr(r, 'fitted_period', lambda: P)
    r.combined_plot([f'label {i}' for i in range(len(filters))], [types.SimpleNamespace(name=n) for n in ('tess', 'jwst', 'jwst')[:len(filters)]])
    return tmp_path / 'firefly_runs', asked


def test_a_joint_fit_gets_both_plots_both_tables_and_a_line(tmp_path, monkeypatch, capsys):
    folder, asked = run(tmp_path, monkeypatch, [one(0, 'TESS', noise=1e-3), one(1, 'JWST', noise=1e-4), one(2, 'JWST', noise=1e-4)])
    assert asked == [('X b', 0, [0, 1], 'label 0', 'TESS'), ('X b', 1, [3, 4], 'label 1', 'JWST'), ('X b', 2, [6, 7], 'label 2', 'JWST')]
    for name in ('X b/X b density combined.png', 'X b/X b density missions.png', 'plots/density/X b combined.png', 'plots/density/X b missions.png'):
        assert (folder / name).stat().st_size > 20000
    curve, filters = pd.read_csv(folder / 'X b' / 'combined_curve.csv'), pd.read_csv(folder / 'X b' / 'combined_filters.csv')
    assert list(curve) == ['Phase', 'Flux', 'Residual', 'Error', 'Points'] and curve.Points.sum() == 1800 and filters.Share.sum() == pytest.approx(1)
    assert list(filters) == ['Filter', 'Label', 'Mission', 'Points', 'Scatter', 'Scale', 'Share']
    out = ' '.join(capsys.readouterr().out.split())
    assert out.startswith('All 3 filters together: the residuals scatter by') and 'times that expected. Weight: JWST 100%, TESS <1%.' in out


def test_a_run_of_several_missions_makes_it_after_the_plots_of_each_filter():
    import inspect
    source = inspect.getsource(Retrieval.make_plots)
    assert source.index('self.density_plots(owners)') < source.index('self.combined_plot(labels, owners)') < source.index('self.collect_folded_plots(')


def test_one_filter_says_nothing_and_a_failure_is_a_line(tmp_path, monkeypatch, capsys):
    folder, asked = run(tmp_path / 'a', monkeypatch, [one(0, 'TESS')]) if (tmp_path / 'a').mkdir() is None else None
    assert asked == [] and capsys.readouterr().out == ''
    (tmp_path / 'b').mkdir()
    run(tmp_path / 'b', monkeypatch, [one(0, 'TESS'), OSError('no file')])
    assert 'Unable to make the plot of every filter (OSError: no file). The fit itself is not affected.' in ' '.join(capsys.readouterr().out.split())


def test_the_drawing_of_a_plot_of_several_filters_names_no_radius(monkeypatch):
    from matplotlib import pyplot as plt

    from firefly.plotting import density
    from firefly.plotting.system import SystemInfo
    d = CombinedData('X b', [one(0, 'TESS', noise=1e-4), one(1, 'JWST', noise=1e-4)], P, SystemInfo(k=0.1, a=11., inc=88., a_err=0.2, k_err=0.001))
    for shared in (True, False):
        d.system.shared_only = shared
        _, ax = plt.subplots()
        ax.plot([-0.04, 0.04], [0.98, 1.01])
        density._annotate(ax, d)
        text = ' '.join(t.get_text() for t in ax.texts)
        assert ('$a/R_\\star = 11.0 \\pm 0.2$' in text) is shared and ('$R_p/R_\\star' in text) is not shared
        plt.close('all')
