"""ADR 0080: points of JWST and CHEOPS curves that lie far from their neighbours."""
import inspect
import types

import numpy as np
import pandas as pd
import pytest

from firefly.analysis.outliers import MANY, bad_points
from firefly.config import FitConfig
from firefly.missions import MISSIONS
from firefly.retrieval import Retrieval

STEP = 20 / 86400           # 20 s


def curve(n=600, seed=1, put=(), size=0.02, noise=2e-4, step=STEP, late=0.):
    t = np.arange(n) * step
    f = 1 - 0.02 * np.clip((60 - np.abs((t - t.mean() - late) * 1440)) / 10, 0, 1) + np.random.default_rng(seed).normal(0, noise, n)        # a transit of 2 h with slopes of 10 minutes
    f[list(put)] += size
    return t, f


def test_only_the_points_far_from_their_neighbours_are_found_on_either_side_and_in_any_order():
    for size in (0.02, -0.02):
        t, f = curve(put=(5, 300, 301, 480), size=size)
        assert np.flatnonzero(bad_points(t, f, 120.)).tolist() == [5, 300, 301, 480]
    mixed = np.random.default_rng(3).permutation(len(t))
    assert np.array_equal(bad_points(t[mixed], f[mixed], 120.), bad_points(t, f, 120.)[mixed])


def test_the_limit_is_eight_robust_scatters():
    assert not bad_points(*curve(put=(300,), size=6.5 * 2e-4, noise=2e-4), 120.).any()
    assert np.mean([bad_points(*curve(put=(300,), size=10 * 2e-4, seed=s), 120.)[300] for s in range(50)]) > 0.9


def test_noise_and_the_slopes_of_a_transit_are_left_alone():
    assert sum(bad_points(*curve(seed=s), 120.).sum() for s in range(200)) == 0
    assert not bad_points(*curve(noise=1e-6), 120.).any() or bad_points(*curve(noise=1e-6), 120.).sum() < 25                # only the corners of a transit without noise
    assert bad_points(*curve(noise=5e-5), 120.).sum() == 0


def test_a_run_of_bad_points_is_found_if_it_is_short_against_three_minutes():
    t, f = curve(n=9000, step=1.4 / 86400, put=range(4000, 4017), size=-0.3, noise=2e-3)                                    # PRISM of WASP-39 b: 1.4 s, up to 17 in a row
    assert bad_points(t, f, 120.)[4000:4017].all()


def test_a_transit_too_short_to_follow_a_short_curve_and_gaps_are_not_judged():
    t, f = curve(put=(300,))
    assert not bad_points(t, f, 8.).any() and bad_points(t, f, 10.).any()                                                    # a quarter of it holds 6 points and 7
    assert not bad_points(t[:32], np.r_[f[:31], 2.], 120.).any() and bad_points(t[:33], np.r_[f[:32], 2.], 120.)[-1]
    f[10:13] = np.nan
    assert np.flatnonzero(bad_points(t, f, 120.)).tolist() == [300]
    assert not bad_points(t, np.ones(len(t)), 120.).any() and not bad_points(t, f, float('nan')).any() and not bad_points(np.zeros(len(t)), f, 120.).any()


def run(tmp_path, monkeypatch, put=(300,), names=('tess', 'jwst'), **settings):
    monkeypatch.chdir(tmp_path)
    config = FitConfig(mission=list(names), **settings)
    config.resolve()
    r = Retrieval('X b', config)
    r.t14 = 120.
    paths = []
    for i, name in enumerate(names):
        t, f = curve(put=put)
        paths.append((str(tmp_path / f'{name}.csv'), i))
        pd.DataFrame({'Time': t, 'Flux': f, 'Flux_err': 2e-4}).to_csv(paths[-1][0], index=False)
    owners = [types.SimpleNamespace(outliers=MISSIONS[n].outliers) for n in names]
    r.check_points(types.SimpleNamespace(curves=paths), [n.upper() for n in names], owners)
    return [len(pd.read_csv(p)) for p, _ in paths], tmp_path / r.exo_folder / 'bad_points.csv'


def words(capsys):
    return ' '.join(capsys.readouterr().out.split())


def test_by_default_they_are_only_reported(tmp_path, monkeypatch, capsys):
    left, table = run(tmp_path, monkeypatch, put=(300, 400))
    assert left == [600, 600] and not table.exists()
    assert words(capsys) == 'JWST has 2 points of 600 far from their neighbours. They can be left out with remove_outliers=True.'
    run(tmp_path, monkeypatch, put=())
    assert capsys.readouterr().out == ''


def test_they_are_left_out_and_listed_when_asked_and_never_for_tess(tmp_path, monkeypatch, capsys):
    left, table = run(tmp_path, monkeypatch, remove_outliers=True)
    assert left == [600, 599] and words(capsys) == 'JWST has 1 point of 600 far from its neighbours. It has been left out.'
    listed = pd.read_csv(table)
    assert listed['filter'].tolist() == ['JWST'] and listed.Time[0] == pytest.approx(300 * STEP) and listed.Flux[0] == pytest.approx(curve(put=(300,))[1][300])


def test_many_are_a_warning(tmp_path, monkeypatch, capsys):
    run(tmp_path, monkeypatch, put=range(5, 600, 40))
    out = words(capsys)
    assert 15 / 600 > MANY and out.startswith('Warning: JWST has 15 points far from their neighbours, which is 2% of the lightcurve. Its depth should not be relied upon.') and 'remove_outliers=True' in out


def test_a_failure_is_a_line_and_the_curve_stays_whole(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr('firefly.analysis.outliers.bad_points', lambda *a: 1 / 0)
    left, _ = run(tmp_path, monkeypatch, remove_outliers=True)
    assert left == [600, 600] and words(capsys).startswith('Unable to look for bad points in jwst.csv (ZeroDivisionError')


def test_only_jwst_and_cheops_are_searched_before_anything_reads_the_curves():
    assert sorted(n for n, m in MISSIONS.items() if m.outliers) == ['cheops', 'jwst']
    source = inspect.getsource(Retrieval.run)
    assert source.index('self.prepare_curves()') < source.index('self.check_points(') < source.index('self.check_placement(') < source.index('self.check_transit(')


def test_the_setting_is_true_or_false():
    with pytest.raises(ValueError, match='remove_outliers'):
        FitConfig(remove_outliers=8).resolve()
