"""ADR 0055 and 0062: firefly(level_bound=0.05). Each curve at its own median, its level bounded, and detrending limits that follow the star's flux (TESS) or the length of the curves."""
import inspect

import numpy as np
import pandas as pd
import pytest

from firefly.config import TESS_LIMIT, TREND_SHARE, FitConfig
from firefly.curves import CurveSet
from firefly.missions import MISSIONS, Mission, TessMission
from firefly.retrieval import Retrieval


def resolved(**settings):
    config = FitConfig(**settings)
    config.resolve()
    return config


def curve(folder, name, level, n=50):
    path = folder / f'{name}.csv'
    pd.DataFrame({'Time': np.arange(n) / n, 'Flux': level * (1 + 1e-3 * np.sin(np.arange(n))), 'Flux_err': level * 1e-3}).to_csv(path, index=False)
    return str(path)


def test_it_is_the_default_for_tess_alone():
    config = resolved()
    assert config.level_bound == 0.05 and config.detrending_limits is None and TESS_LIMIT == 1000          # the limits follow the curves, once those are cut
    assert Retrieval('X b', config).transitfit_options()['normalise_limits'] == [0.95, 1.05]
    config.resolve()                                                                 # again: nothing moves
    assert config.level_bound == 0.05 and config.detrending_limits is None


@pytest.mark.parametrize('others', [['jwst'], ['cheops'], ['hst', 'jwst']])
def test_it_is_the_default_for_tess_with_another_mission(others):
    """ADR 0062: five pairs of fits with JWST or CHEOPS, the owner's choice of 2026-12-27."""
    config = resolved(mission=['tess', *others])
    assert config.level_bound == 0.05 and config.detrending_limits is None and config.error_scaling is True
    assert Retrieval('X b', config).transitfit_options()['normalise_limits'] == [0.95, 1.05]


@pytest.mark.parametrize('settings, limits', [
    (dict(level_bound=False), [[-1000, 1000]]), (dict(fit_ttv=True), [[-1000, 1000]]), (dict(normalise=False), [[-1000, 1000]]), (dict(detrending_limits=[[-500, 500]]), [[-500, 500]]),
    (dict(detrending_list=[['custom', np.polyval]]), [[-1000, 1000]]), (dict(mission='jwst'), [[-1, 1]]), (dict(mission=['kepler', 'jwst']), [[-1, 1]]),
    (dict(mission=['tess', 'jwst'], level_bound=False), [[-1, 1]]), (dict(mission=['tess', 'jwst'], detrending_limits=[[-1, 1]]), [[-1, 1]]), (dict(mission=['tess', 'jwst'], normalise=False), [[-1, 1]])])
def test_it_is_off_where_it_was_turned_off_or_was_not_tested(settings, limits):
    config = resolved(**settings)
    assert config.level_bound is False and config.detrending_limits == limits
    assert 'normalise_limits' not in Retrieval('X b', config).transitfit_options()
    again = resolved(**{k: v for k, v in config.record() if k in ('mission', 'level_bound', 'detrending_limits', 'fit_ttv', 'normalise', 'detrending_list')})         # from what variables.txt holds
    assert again.level_bound is False and again.detrending_limits == limits


def test_a_bound_that_is_asked_for_is_used_in_a_timing_fit():
    assert resolved(fit_ttv=True, level_bound=0.05).level_bound == 0.05


@pytest.mark.parametrize('bound', [0.05, 0.1])
def test_the_bound_reaches_transitfit_under_a_name_it_has(bound):
    from firefly.transitfit import run_retrieval
    options = Retrieval('X b', resolved(level_bound=bound)).transitfit_options()
    assert options == dict(allow_ttv=False, normalise_limits=[pytest.approx(1 - bound), pytest.approx(1 + bound)], ldtk_uncertainty_multiplier=10.)
    assert 'normalise_limits' in inspect.signature(run_retrieval).parameters
    from firefly.transitfit.lightcurve import LightCurve
    light = LightCurve(np.arange(5.), np.ones(5), np.full(5, 1e-3))
    assert light.set_normalisation(options['normalise_limits']) == (1.0, 1 - bound, 1 + bound)


@pytest.mark.parametrize('bad', [0, 1, -0.1, '5%', True, 5])
def test_a_bound_that_is_not_a_fraction_is_refused(bad):
    with pytest.raises(ValueError, match='level_bound must be'):
        resolved(level_bound=bad)


def run(tmp_path, monkeypatch, levels, **settings):
    '''prepare_curves of a TESS run whose sectors have the median fluxes `levels`: (run, CurveSet).'''
    monkeypatch.chdir(tmp_path)
    r = Retrieval('X b', resolved(**settings))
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
    assert 'kept within 5% of 1, with detrending limits of +-0.025 of the flux per day.' in out


def test_limits_the_user_gave_are_kept(tmp_path, monkeypatch, capsys):
    r, _ = run(tmp_path, monkeypatch, [2e4], level_bound=0.05, detrending_limits=[[-0.3, 0.3]])
    assert r.config.detrending_limits == [[-0.3, 0.3]] and '+-0.3 of the flux per day' in capsys.readouterr().out


def test_without_it_the_curves_stay_in_raw_flux_and_nothing_is_said(tmp_path, monkeypatch, capsys):
    r, curves = run(tmp_path, monkeypatch, [2e4, 1e5], level_bound=False)
    assert [pd.read_csv(p).Flux.median() for p in curves.paths] == pytest.approx([2e4, 1e5], rel=1e-3)
    assert r.config.detrending_limits == [[-1000, 1000]] and 'Levels:' not in capsys.readouterr().out and np.isnan(curves.median_level())


def test_the_flux_of_the_star_is_that_of_the_curves_that_are_kept(tmp_path):
    curves = CurveSet(0., 1., 60., .25, 12, seed=1)
    for i, level in enumerate([1e3, 2e3, 9e3]):
        curves.add(curve(tmp_path, f'c{i}', level), 0, normalised=True)
    assert curves.median_level() == pytest.approx(2e3, rel=1e-3)
    curves.curves = curves.curves[2:]                          # as curve_sample leaves it
    assert curves.median_level() == pytest.approx(9e3, rel=1e-3)


# --- every other choice of missions (ADR 0062) ----------------------------------------------------------

@pytest.mark.parametrize('half, order, limit', [(2.05, 2, 0.02 / 2.05), (1.0, 2, 0.02), (0.63, 2, 0.02 / 0.63 ** 2), (0.14, 2, 1.0), (0.25, 1, 0.08), (0.5, 3, 0.16)])
def test_no_term_may_change_the_flux_by_more_than_the_share_at_the_end_of_a_curve_and_none_is_wider_than_today(half, order, limit):
    assert TREND_SHARE == 0.02 and Mission.trend_limit(half, 1., order) == pytest.approx(limit)
    assert all(m.trend_limit is Mission.trend_limit for name, m in MISSIONS.items() if name != 'tess')


def test_tess_keeps_its_own_rule_in_a_joint_fit():
    assert TessMission.trend_limit(0.14, 189_800, 2) == pytest.approx(0.005269, rel=1e-3)         # KELT-11 b, ADR 0055
    assert TessMission.trend_limit(0.14, 500, 2) == 1.


def own(name, limit_from=Mission, detrending=None):
    '''A stand-in mission: its curves are `made`, (filter label, path) pairs that need no cutting.'''
    class Made:
        exposure, timed, settings = None, True, staticmethod(lambda: None)
        trend_limit = staticmethod(limit_from.trend_limit)
        extra_detrending = {'off': (['off'], [-1, 1])}
        fetch = staticmethod(lambda filters: iter(()))
        made = []

        def presplit(self, filters):
            for label, path in self.made:
                yield filters.add((name, label), 500, 900, label, self), path

        def curve_info(self, csv):
            return dict(source_epoch=None, **({'detrending': detrending} if detrending else {}))
    mission = Made()
    mission.name, mission.made = name, []
    return mission


def visit(folder, name, level, half, epoch, n=61):
    '''A csv of one curve that reaches `half` days either side of the transit at `epoch` (days).'''
    path = folder / f'{name}.csv'
    pd.DataFrame({'Time': epoch + np.linspace(-half, half, n), 'Flux': level * (1 + 1e-3 * np.sin(np.arange(n))), 'Flux_err': level * 1e-3}).to_csv(path, index=False)
    return str(path)


def joint(tmp_path, monkeypatch, **settings):
    '''prepare_curves of a fit of TESS (two curves of 1e5 e-/s), a space telescope with long curves, ground curves of two bands and curves that were detrended already.'''
    monkeypatch.chdir(tmp_path)
    tess, space, ground, clean = own('tess', TessMission), own('space'), own('ground'), own('clean', detrending='off')
    tess.made = [('TESS', visit(tmp_path, f't{i}', 1e5, 0.3, 2.5 * i)) for i in range(2)]
    clean.made = [('clean', visit(tmp_path, 'k', 3., 0.1, 5.))]
    space.made = [('space', visit(tmp_path, f's{i}', 7., 1.2, 2.5 * i)) for i in range(3)]
    ground.made = [('g', visit(tmp_path, 'g', 1., 0.2, 7.5)), ('r', visit(tmp_path, 'r', 1., 0.1, 7.5))]
    r = Retrieval('X b', resolved(mission=['tess', 'jwst'], **settings))
    monkeypatch.setattr(r, 'chosen_missions', lambda: [tess, clean, space, ground])
    monkeypatch.setattr(r, 'curve_set', lambda: CurveSet(0., 2.5, 60., .25, 12, seed=1))
    return r, *r.prepare_curves()


LIMITS = {'TESS': 0.01, 'clean': None, 'space': 0.02 / 1.2, 'g': 0.5, 'r': 1.0}


def test_each_filter_of_a_joint_fit_gets_the_limit_of_its_own_curves(tmp_path, monkeypatch, capsys):
    r, curves, rows, labels, owners = joint(tmp_path, monkeypatch, level_bound=0.05)
    models, limits = r.detrending_models()
    for path, f in curves.curves:
        k = curves.meta[path]['detrending']
        assert models[k] == (['off'] if labels[f] == 'clean' else ['nth order', 2])
        assert labels[f] == 'clean' or limits[k] == [pytest.approx(-LIMITS[labels[f]], rel=1e-3), pytest.approx(LIMITS[labels[f]], rel=1e-3)]
    assert len(models) == len(limits) == 6 and r.config.detrending_limits == [[-1, 1]]
    options = r.transitfit_options()
    assert options['normalise_limits'] == [0.95, 1.05] and options['error_scaling'] is True and options['ldtk_uncertainty_multiplier'] == 10
    out = ' '.join(capsys.readouterr().out.split())
    assert 'Levels: each lightcurve is kept within 5% of 1, with detrending limits, as a fraction of the flux per day, of TESS +-0.01, space +-0.0167, g +-0.5, r +-1.' in out
    (tmp_path / 'firefly_runs' / 'X b').mkdir(parents=True, exist_ok=True)
    r.write_variables()
    assert "detrending_limits_by_filter={'filter 0, TESS': 0.0" in (tmp_path / 'firefly_runs' / 'X b' / 'variables.txt').read_text().replace('\n', '')


def test_transitfit_gives_every_curve_the_limits_of_its_filter(tmp_path, monkeypatch):
    '''TransitFit's own Retriever, asked for its priors on what the run would pass it. Nothing is sampled.'''
    from firefly.transitfit.retriever import Retriever
    r, curves, rows, labels, owners = joint(tmp_path, monkeypatch, level_bound=0.05)
    data, priors = str(tmp_path / 'data.csv'), str(tmp_path / 'priors.csv')
    curves.write_data_paths(data)
    pd.DataFrame([['P', 'fixed', 2.5, '', ''], ['t0', 'gaussian', 0., 7e-3, ''], ['a', 'gaussian', 0.04, 0.008, ''], ['inc', 'gaussian', 88., 4., ''], ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', '']]
                 + [['rp', 'uniform', 0.05, 0.15, i] for i in range(len(labels))], columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(priors, index=False)
    models, limits = r.detrending_models()
    given = Retriever(data, priors, 1, len(labels), len(curves), detrending_list=models, detrending_limits=limits, host_r=(1., .01), normalise_limits=r.transitfit_options()['normalise_limits'],
                      error_scaling=True, error_scaling_limits=[1e-7, 1e-2])
    info, _ = given._get_priors_and_curves(given.all_lightcurves, 'independent')
    seen = {}
    for name, _, f, epoch in info.fitting_params:
        if name == 'norm' or name.startswith('d'):
            prior = info.priors[name][0, f, epoch]
            seen.setdefault(epoch, []).append((name, prior.low_lim, prior.high_lim))
    assert len(seen) == len(curves)
    for epoch, (path, f) in enumerate(curves.curves):
        limit = LIMITS[labels[f]]
        assert ('norm', 0.95, 1.05) in seen[epoch]
        assert sorted(n.split('_')[0] for n, *_ in seen[epoch] if n != 'norm') == ([] if limit is None else ['d0', 'd1'])
        assert all((low, high) == (pytest.approx(-limit, rel=1e-3), pytest.approx(limit, rel=1e-3)) for n, low, high in seen[epoch] if n != 'norm')


def test_a_joint_fit_without_it_is_what_it_was(tmp_path, monkeypatch, capsys):
    r, curves, rows, labels, owners = joint(tmp_path, monkeypatch, level_bound=False)
    models, limits = r.detrending_models()
    assert models == [['nth order', 2], ['off']] and limits == [[-1, 1], [-1, 1]] and r.trend_limits == {} and 'normalise_limits' not in r.transitfit_options()
    assert [curves.meta[p]['detrending'] for p in curves.paths] == [1 if labels[f] == 'clean' else 0 for _, f in curves.curves] and 'Levels' not in capsys.readouterr().out


def test_a_joint_fit_keeps_the_limits_the_user_gave(tmp_path, monkeypatch, capsys):
    r, curves, *_ = joint(tmp_path, monkeypatch, level_bound=0.1, detrending_limits=[[-0.3, 0.3]])
    assert r.detrending_models()[1] == [[-0.3, 0.3], [-1, 1]] and r.transitfit_options()['normalise_limits'] == [0.9, 1.1]
    assert 'with the detrending limits given by the user, +-0.3' in ' '.join(capsys.readouterr().out.split())


def test_a_model_of_the_users_own_keeps_todays_limit(tmp_path, monkeypatch):
    model = ['custom', len, [1], [1], [1]]
    r, curves, *_ = joint(tmp_path, monkeypatch, level_bound=0.05, detrending_list=[model])
    models, limits = r.detrending_models()
    assert models == [model, ['off']] + [model] * 4 and limits == [[-1, 1]] * 2 + [[-1., 1.]] * 4


def test_a_visit_of_hst_keeps_its_own_model_and_limits():
    from firefly.missions.hst_systematics import WFC3_LIMITS
    config = resolved(level_bound=0.05, mission=['hst'])
    r = Retrieval('X b', config)
    curves = CurveSet(0., 1., 60., .25, 12)
    curves.curves, curves.meta = [('v.csv', 0)], {'v.csv': dict(detrending=1, level=1.)}
    r.extra_models['wfc3'] = (1, ['custom', len], WFC3_LIMITS)
    r.limit_trends(curves, ['HST'], [None])
    assert r.detrending_models() == ([['nth order', 2], ['custom', len]], [[-1, 1], [-1, 1]]) and curves.meta['v.csv']['detrending'] == 1 and r.trend_limits == {}


def test_the_length_of_a_filters_curves_is_the_middle_one_of_those_that_are_kept(tmp_path):
    curves = CurveSet(0.01, 2.5, 60., .25, 12)
    for i, half in enumerate([0.1, 0.4, 0.2]):
        curves.add(visit(tmp_path, f'c{i}', 1., half, 2.5 * i), 0)
    curves.add(visit(tmp_path, 'other', 1., 0.9, 5.), 1)
    assert curves.half_length(0) == pytest.approx(0.21) and curves.half_length(1) == pytest.approx(0.91)         # the transit is 0.01 d after the middle


def test_the_verdict_measures_each_coefficient_against_its_own_limit(tmp_path):
    from firefly.analysis import verdict
    (tmp_path / 'output_parameters').mkdir()
    rows = [['d0_0', 0.5], ['d0_2', 0.0095], ['d1_2', 0.001], ['d0_3', 0.5], ['d1_3', 0.02]]
    pd.DataFrame([[n, '-', 0, 0, v, 0.001] for n, v in rows], columns=['Parameter', 'Telescope', 'Filter', 'Epoch', 'Best', 'Error']).to_csv(tmp_path / 'output_parameters' / 'Complete_results.csv', index=False)
    assert verdict.gather(str(tmp_path), detrending_limit={2: 0.01, 3: 1.})['at_limit'] == pytest.approx(0.25)
    assert verdict.gather(str(tmp_path), detrending_limit=0.5)['at_limit'] == 1.                # one number is the run's own model, as before
    assert 'at_limit' not in verdict.gather(str(tmp_path))


def test_a_run_judges_its_fit_by_the_limits_of_each_filter(tmp_path, monkeypatch):
    from firefly import retrieval
    r, *_ = joint(tmp_path, monkeypatch, level_bound=0.05)
    seen = []
    monkeypatch.setattr(retrieval.checks.verdict, 'gather', lambda folder, detrending_limit=None, **rest: seen.append(detrending_limit) or 1 / 0)
    assert r.show_verdict() is None and seen == [r.trend_limits]
    assert seen[0] == {k: limits[1] for k, limits in enumerate(r.detrending_models()[1]) if k > 1} and len(seen[0]) == 4
    plain, *_ = joint(tmp_path, monkeypatch, level_bound=False)
    plain.show_verdict()
    assert seen[1] == 1
