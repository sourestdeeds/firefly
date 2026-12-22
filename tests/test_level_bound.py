"""ADR 0055: firefly(level_bound=0.05). Each TESS curve at its own median, its level bounded, and the detrending limits a share of the star's flux."""
import inspect

import numpy as np
import pandas as pd
import pytest

from firefly.config import TESS_LIMIT, FitConfig
from firefly.curves import CurveSet
from firefly.retrieval import MultiRetrieval


def resolved(**settings):
    config = FitConfig(**settings)
    config.resolve()
    return config


def curve(folder, name, level, n=50):
    path = folder / f'{name}.csv'
    pd.DataFrame({'Time': np.arange(n) / n, 'Flux': level * (1 + 1e-3 * np.sin(np.arange(n))), 'Flux_err': level * 1e-3}).to_csv(path, index=False)
    return str(path)


def test_it_is_off_unless_asked_for():
    config = resolved()
    assert config.level_bound is None and config.detrending_limits == [[-1000, 1000]] and TESS_LIMIT == 1000
    assert 'normalise_limits' not in MultiRetrieval('X b', config).transitfit_options()


@pytest.mark.parametrize('bound', [0.05, 0.1])
def test_the_bound_reaches_transitfit_under_a_name_it_has(bound):
    from transitfit import run_retrieval
    options = MultiRetrieval('X b', resolved(level_bound=bound)).transitfit_options()
    assert options == dict(allow_ttv=False, normalise_limits=[pytest.approx(1 - bound), pytest.approx(1 + bound)])
    assert 'normalise_limits' in inspect.signature(run_retrieval).parameters
    from transitfit.lightcurve import LightCurve
    light = LightCurve(np.arange(5.), np.ones(5), np.full(5, 1e-3))
    assert light.set_normalisation(options['normalise_limits']) == (1.0, 1 - bound, 1 + bound)


@pytest.mark.parametrize('bad', [0, 1, -0.1, '5%', True, 5])
def test_a_bound_that_is_not_a_fraction_is_refused(bad):
    with pytest.raises(ValueError, match='level_bound must be'):
        resolved(level_bound=bad)


def test_with_another_mission_it_is_ignored_and_the_run_says_so(capsys):
    config = resolved(level_bound=0.05, mission=['tess', 'jwst'])
    assert config.level_bound is None and config.detrending_limits == [[-1, 1]] and 'level_bound is for TESS alone' in capsys.readouterr().out
    assert 'normalise_limits' not in MultiRetrieval('X b', config).transitfit_options()


def run(tmp_path, monkeypatch, levels, **settings):
    '''prepare_curves of a TESS run whose sectors have the median fluxes `levels`: (run, CurveSet).'''
    monkeypatch.chdir(tmp_path)
    r = MultiRetrieval('X b', resolved(**settings))
    paths = [curve(tmp_path, f'c{i}', level) for i, level in enumerate(levels)]

    class Mission:
        name, settings = 'tess', staticmethod(lambda: None)

        @staticmethod
        def fetch(filters):
            filters.add('TESS', 'f.csv', '', 'TESS', Mission)
            return iter([(0, p) for p in paths])
        presplit = staticmethod(lambda filters: iter(()))
    monkeypatch.setattr(r, 'chosen_missions', lambda: [Mission])
    monkeypatch.setattr(r, 'curve_set', lambda: CurveSet(0., 1., 60., .25, 12, seed=1))
    monkeypatch.setattr(CurveSet, 'split', lambda self, csv, idx, normalised=False, label=None, **info: self.add(csv, idx, normalised, **info))
    return r, r.prepare_curves()[0]


def test_every_curve_is_at_1_and_the_limits_follow_the_flux_of_the_star(tmp_path, monkeypatch, capsys):
    r, curves = run(tmp_path, monkeypatch, [2e4, 1e5, 4e4], level_bound=0.05)            # sectors that differ by far more than the bound
    assert [pd.read_csv(p).Flux.median() for p in curves.paths] == pytest.approx([1, 1, 1])
    assert pd.read_csv(curves.paths[1]).Flux_err.iloc[0] == pytest.approx(1e-3, rel=1e-3)
    assert r.config.detrending_limits == [[pytest.approx(-0.025, rel=1e-3), pytest.approx(0.025, rel=1e-3)]] == r.detrending_models()[1]
    out = ' '.join(capsys.readouterr().out.split())
    assert 'held within 5% of 1, detrending limits +-0.025 of the flux per day (ADR 0055)' in out


def test_limits_the_user_gave_are_kept(tmp_path, monkeypatch, capsys):
    r, _ = run(tmp_path, monkeypatch, [2e4], level_bound=0.05, detrending_limits=[[-0.3, 0.3]])
    assert r.config.detrending_limits == [[-0.3, 0.3]] and '+-0.3 of the flux per day' in capsys.readouterr().out


def test_without_it_the_curves_stay_in_raw_flux_and_nothing_is_said(tmp_path, monkeypatch, capsys):
    r, curves = run(tmp_path, monkeypatch, [2e4, 1e5])
    assert [pd.read_csv(p).Flux.median() for p in curves.paths] == pytest.approx([2e4, 1e5], rel=1e-3)
    assert r.config.detrending_limits == [[-1000, 1000]] and 'Levels:' not in capsys.readouterr().out and np.isnan(curves.median_level())


def test_the_flux_of_the_star_is_that_of_the_curves_that_are_kept(tmp_path):
    curves = CurveSet(0., 1., 60., .25, 12, seed=1)
    for i, level in enumerate([1e3, 2e3, 9e3]):
        curves.add(curve(tmp_path, f'c{i}', level), 0, normalised=True)
    assert curves.median_level() == pytest.approx(2e3, rel=1e-3)
    curves.curves = curves.curves[2:]                          # as curve_sample leaves it
    assert curves.median_level() == pytest.approx(9e3, rel=1e-3)
