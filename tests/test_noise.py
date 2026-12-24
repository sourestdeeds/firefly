"""ADR 0081: noise that is correlated in time, its strength and TransitFit's likelihood with it."""
import json
import multiprocessing
import os
import pickle
import types

import batman
import numpy as np
import pandas as pd
import pytest

from firefly import correlated, supersample
from firefly.analysis.noise import MODES, Slow, in_curve, strength, waves
from firefly.config import FitConfig
from firefly.missions import MISSIONS
from firefly.retrieval import Retrieval

P, K, A, INC = 3., 0.1, 9., 88.


def curve(amplitude=0., g=2., white=2e-4, n=400, seed=1, epoch=0, k=K):
    rng = np.random.default_rng(seed)
    t = np.linspace(-0.15, 0.15, n)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, k, A, INC, 0., 90., [0.4, 0.2], 'quadratic'
    F, cycles = waves(t)
    flux = batman.TransitModel(p, t).light_curve(p) + rng.normal(0, white, n) + F @ (rng.normal(size=len(cycles)) * amplitude * cycles ** (-g / 2))
    return t + epoch * P, flux


def test_the_low_rank_form_is_the_dense_covariance():
    rng = np.random.default_rng(2)
    t, white, r = np.sort(rng.uniform(0, 0.3, 200)), rng.uniform(1, 2, 200) * 1e-8, rng.normal(0, 2e-4, 200)
    slow = Slow(t, 2e-4, 1.7)
    dense = np.diag(white) + (slow.F * slow.variance) @ slow.F.T
    want = r @ np.linalg.solve(dense, r) + np.linalg.slogdet(dense)[1]
    for _ in range(2):                                                              # the second time from what is remembered
        assert (r ** 2 / white).sum() + np.log(white).sum() + slow.extra(r, white) == pytest.approx(want, abs=1e-8)
    other = 2 * white
    np.fill_diagonal(dense, np.diag(dense) + white)
    assert (r ** 2 / other).sum() + np.log(other).sum() + slow.extra(r, other) == pytest.approx(r @ np.linalg.solve(dense, r) + np.linalg.slogdet(dense)[1], abs=1e-8)
    assert Slow(t, 0., 1.).extra(r, white) == 0.


def test_a_baseline_that_was_taken_out_is_free_again():
    t = np.linspace(0, 0.3, 300)
    slow, white, r = Slow(t, 2e-4, 2., baseline=True), np.full(300, 4e-8), np.random.default_rng(5).normal(0, 2e-4, 300)
    trend = 2e-3 - 3e-3 * t / 0.3 + 1e-3 * (t / 0.3) ** 2
    cost = lambda x, s: (x ** 2 / white).sum() + s.extra(x, white)  # noqa: E731
    assert cost(r + trend, slow) == pytest.approx(cost(r, slow), abs=1.) and cost(r + trend, Slow(t, 2e-4, 2.)) > cost(r, Slow(t, 2e-4, 2.)) + 20


def test_the_waves_reach_from_the_length_of_the_curve_to_twenty_minutes():
    assert waves(np.linspace(0, 0.1, 50))[1].tolist() == 2 * list(range(1, 8)) and max(waves(np.linspace(0, 3, 500))[1]) == MODES and max(waves(np.linspace(0, 0.005, 50))[1]) == 1


def test_the_strength_is_found_under_a_transit_and_white_noise_has_none():
    for amplitude, g in ((2e-4, 1.), (4e-4, 3.)):
        found = np.array([in_curve(*curve(amplitude, g, seed=s), P, 0., K * 1.1, A * 0.9, 0.35) for s in range(8)])
        assert np.median(found[:, 0]) == pytest.approx(amplitude, rel=0.35) and np.median(found[:, 1]) == pytest.approx(g, abs=0.6) and np.median(found[:, 2]) == pytest.approx(2e-4, rel=0.1)
    found = [in_curve(*curve(seed=s), P, 0., K, A, 0.3)[0] for s in range(12)]
    assert sum(a == 0 for a in found) >= 3 and np.median(found) < 5e-5                      # a quarter of the white noise at most


def test_a_long_curve_is_averaged_and_its_white_noise_is_still_that_of_a_point():
    t, r = np.linspace(0, 0.3, 9000), np.random.default_rng(4).normal(0, 1e-3, 9000)
    assert strength(t, r, np.vander(t, 3))[2] == pytest.approx(1e-3, rel=0.05)


def test_one_wild_point_does_not_count():
    t, f = curve()
    f[50] += 0.05
    assert in_curve(t, f, P, 0., K, A, 0.3)[2] == pytest.approx(2e-4, rel=0.1)


def written(folder, curves):
    rows = []
    for i, (t, f) in enumerate(curves):
        pd.DataFrame({'Time': t, 'Flux': f, 'Flux_err': 1.5e-4}).to_csv(folder / f'c{i}.csv', index=False)
        rows.append([str(folder / f'c{i}.csv'), 0, 0, i, 0])
    pd.DataFrame(rows, columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']).to_csv(folder / 'data.csv', index=False)
    pd.DataFrame([['P', 'fixed', P, '', ''], ['t0', 'gaussian', 0., 0.003, ''], ['a', 'gaussian', A / 215.032, 0.2 * A / 215.032, ''], ['inc', 'gaussian', 88., 4., ''], ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''],
                  ['rp', 'uniform', 0.05, 0.15, 0]], columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(folder / 'priors.csv', index=False)
    pd.DataFrame([[0, 423, 897]], columns=['filter_idx', 'low_wl', 'high_wl']).to_csv(folder / 'filters.csv', index=False)


def known(curves, amplitude=2e-4, alone=None):
    return [dict(filter=0, start=float(t.min()), end=float(t.max()), points=len(t), alone=len(curves) == 1 if alone is None else alone, amplitude=amplitude, steepness=2.) for t, _ in curves]


def likelihood(folder, jitter):
    '''(TransitFit's likelihood object as the retriever would make it, the parameters of a cube in the middle of the priors).'''
    import transitfit.retriever as retriever
    given = retriever.Retriever(str(folder / 'data.csv'), str(folder / 'priors.csv'), 1, 1, 1, detrending_list=[['nth order', 2]], detrending_limits=[[-1, 1]], host_r=(1., .01), normalise=True,
                                error_scaling=jitter, error_scaling_limits=[1e-7, 1e-2])
    info, light = given._get_priors_and_curves(given.all_lightcurves, 'independent', detrend=True, normalise=True)
    made = retriever.LikelihoodCalculator(light, info)
    return made, lambda u: info._interpret_param_array(info._convert_unit_cube(np.array(u)[:len(info.fitting_params)]))


@pytest.mark.parametrize('jitter', [False, True])
def test_transitfits_likelihood_is_its_own_without_slow_noise_and_the_dense_one_with_it(tmp_path, jitter):
    curves = [curve(2e-4, seed=1), curve(2e-4, seed=2, epoch=1)]
    written(tmp_path, curves)
    cubes = np.random.default_rng(3).uniform(0.3, 0.7, (4, 40))
    plain, params = likelihood(tmp_path, jitter)
    assert type(plain) is not correlated.Correlated
    want = [plain.find_likelihood(params(u)) for u in cubes]
    with correlated.correlated(known(curves, amplitude=0.)):
        none, params = likelihood(tmp_path, jitter)
        assert isinstance(none, correlated.Correlated) and [none.find_likelihood(params(u)) for u in cubes] == pytest.approx(want, abs=1e-9)
    with correlated.correlated(known(curves)):
        slow, params = likelihood(tmp_path, jitter)
        copy = pickle.loads(pickle.dumps(slow))                                         # as a worker gets it
        for u, white_only in zip(cubes, want):
            values = params(u)
            got, extra = slow.find_likelihood(values), 0.
            for i, noise in slow.slow.items():
                model, (flux, error) = slow.batman_models[i].last, slow.lightcurves[i].last
                v, r = error ** 2 + ((values['escale'][i] * model) ** 2 if jitter else 0.), model - flux
                dense = np.diag(v) + (noise.F * noise.variance) @ noise.F.T
                extra += r @ np.linalg.solve(dense, r) + np.linalg.slogdet(dense)[1] - (r ** 2 / v).sum() - np.log(v).sum()
            assert len(slow.slow) == 2 and got == pytest.approx(white_only - 0.5 * extra, rel=1e-9) and copy.find_likelihood(values) == pytest.approx(got, rel=1e-12)


def test_a_model_without_a_transit_keeps_transitfits_penalty(tmp_path):
    written(tmp_path, [curve(2e-4)])
    plain, params = likelihood(tmp_path, False)
    values = params(np.full(40, 0.5))
    for i in np.ndindex(values['inc'].array.shape if hasattr(values['inc'], 'array') else ()):
        values['inc'].array[i] = 60.
    want = plain.find_likelihood(values)
    with correlated.correlated(known([curve(2e-4)])):
        assert want < -4e6 and likelihood(tmp_path, False)[0].find_likelihood(values) == want


def test_a_curve_is_known_by_its_time_and_a_folded_one_only_if_it_is_alone():
    one, two = known([curve(), curve(epoch=1)])
    at = lambda epoch, n=400, f=0: types.SimpleNamespace(filter_idx=f, times=np.linspace(-0.15, 0.15, n) + epoch * P)  # noqa: E731
    two['amplitude'] = 5e-4
    assert correlated.strength_of(at(1), [one, two]) == (5e-4, 2.) and correlated.strength_of(at(0), [one, two]) == (2e-4, 2.)
    assert correlated.strength_of(at(0, 800), [one, two]) is None and correlated.strength_of(at(5), [one, two]) is None and correlated.strength_of(at(0, f=1), [one, two]) is None
    assert correlated.strength_of(at(5), known([curve()])) == (2e-4, 2.)


def _in_a_worker(x):
    import transitfit.retriever as retriever
    with correlated.correlated():
        return retriever.LikelihoodCalculator.__name__, correlated.settings()


def test_everything_is_put_back_and_a_spawned_worker_gets_the_strengths():
    import transitfit.retriever as retriever
    before = retriever.LikelihoodCalculator, retriever._run_batch
    with pytest.raises(ZeroDivisionError):
        with supersample.supersampled({0: (0.02, 7)}), correlated.correlated(known([curve()])):
            assert retriever._run_batch is correlated.run_batch and pickle.loads(pickle.dumps(retriever._run_batch)) is correlated.run_batch
            with multiprocessing.get_context('spawn').Pool(1) as pool:
                assert pool.map(_in_a_worker, [0]) == [('Correlated', known([curve()]))]
            1 / 0
    assert (retriever.LikelihoodCalculator, retriever._run_batch) == before and correlated.ENV not in os.environ and supersample.ENV not in os.environ


def test_a_batch_is_smeared_as_well_if_the_run_smears(monkeypatch):
    monkeypatch.setattr(supersample, 'run_batch', lambda x: 'smeared')
    monkeypatch.setattr(supersample, 'ORIGINAL_RUN_BATCH', lambda x: 'plain')
    assert correlated.run_batch(0) == 'plain'
    monkeypatch.setenv(supersample.ENV, '{}')
    assert correlated.run_batch(0) == 'smeared'


@pytest.mark.slow
def test_a_real_transitfit_fit_finds_the_planet_under_slow_noise(tmp_path, monkeypatch):
    from transitfit import run_retrieval
    monkeypatch.chdir(tmp_path)
    data = [curve(4e-4, 2.5, seed=5)]
    written(tmp_path, data)
    seen = {}
    for name, strengths in (('plain', []), ('slow', known(data, 4e-4))):
        np.random.seed(1)
        with correlated.correlated(strengths):
            run_retrieval('data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01), fitting_mode='folded', ld_fit_method='independent', normalise=True, detrend=True, detrending_list=[['nth order', 2]], detrending_limits=[[-1, 1]],
                          error_scaling=True, error_scaling_limits=[1e-7, 1e-2], nlive=100, dynesty_sample='rslice', plot=False, results_output_folder=f'{name}', final_lightcurve_folder=f'{name}_curves', plot_folder=f'{name}_plots')
        for stage, path in (('end', 'Complete_results.csv'), ('first', 'filter_0_parameters/filter_0_summary.csv')):
            table = pd.read_csv(f'{name}/{path}', dtype=str).drop_duplicates('Parameter').set_index('Parameter')
            seen[name, stage] = {p: (float(table.Best[p]), float(table.Error[p])) for p in ('rp/r*', 't0')}
    late, error = seen['plain', 'end']['t0']
    assert abs(late) > 5 * error                                                        # 60 s off, with an error of 7: what the independent points make of it
    for name, truth in (('t0', 0.), ('rp/r*', K)):
        value, error = seen['slow', 'end'][name]
        assert abs(value - truth) < 3 * error and error > 0.7 * seen['slow', 'first'][name][1]     # the folded stage does not take the baseline as known


def run(tmp_path, monkeypatch, names=('tess', 'jwst'), amplitude=4e-4, copies=1, **settings):
    monkeypatch.chdir(tmp_path)
    config = FitConfig(mission=list(names), **settings)
    config.resolve()
    r = Retrieval('X b', config)
    os.makedirs(r.exo_folder, exist_ok=True)
    written(tmp_path, [curve(amplitude, seed=s, epoch=s) for s in range(1, copies + 1)])
    r.priors_csv, r.host_r = str(tmp_path / 'priors.csv'), (1., .01)
    curves = types.SimpleNamespace(curves=[(str(tmp_path / f'c{c}.csv'), i) for i in range(len(names)) for c in range(copies)])
    return r.measure_noise(curves, [n.upper() for n in names], [types.SimpleNamespace(slow_noise=MISSIONS[n].slow_noise) for n in names]), tmp_path / r.exo_folder / 'noise.json'


def test_a_run_measures_it_only_when_asked_and_not_for_tess(tmp_path, monkeypatch, capsys):
    assert run(tmp_path, monkeypatch) == ([], tmp_path / 'firefly' / 'X b' / 'noise.json') and capsys.readouterr().out == ''
    found, path = run(tmp_path, monkeypatch, correlated_noise=True)
    out = ' '.join(capsys.readouterr().out.split())
    assert [c['filter'] for c in found] == [1] and found[0]['alone'] and json.loads(path.read_text())[0]['label'] == 'JWST'
    assert out.startswith('Correlated noise: JWST ') and 'ppm for each point)' in out and 'fitting_mode' not in out
    assert sorted(n for n, m in MISSIONS.items() if m.slow_noise) == ['cheops', 'jwst']


def test_a_run_says_when_there_is_none_when_it_fails_and_when_folding_loses_it(tmp_path, monkeypatch, capsys):
    assert run(tmp_path, monkeypatch, amplitude=0., correlated_noise=True)[0] == [] and 'none was found' in ' '.join(capsys.readouterr().out.split())
    assert len(run(tmp_path, monkeypatch, copies=3, correlated_noise=True)[0]) == 3 and "use fitting_mode='all'" in ' '.join(capsys.readouterr().out.split())
    monkeypatch.setattr('firefly.analysis.noise.in_curve', lambda *a: 1 / 0)
    assert run(tmp_path, monkeypatch, correlated_noise=True)[0] == [] and 'its points are taken as independent (ZeroDivisionError' in ' '.join(capsys.readouterr().out.split())


def test_the_setting_is_true_or_false():
    with pytest.raises(ValueError, match='correlated_noise'):
        FitConfig(correlated_noise=0.5).resolve()


def test_the_spectrum_falls_and_weak_noise_counts():
    slow = Slow(np.linspace(0, 0.1, 50), 1e-4, 2.)
    assert slow.variance[:3] == pytest.approx([1e-8, 1e-8 / 4, 1e-8 / 9]) and slow.variance[7] == pytest.approx(1e-8)
    weak = [in_curve(*curve(8e-5, 1.5, seed=s), P, 0., K, A, 0.3)[0] for s in range(10)]          # 0.4 of the white noise: ln L is better by a few, not by 30
    assert sum(a > 0 for a in weak) >= 9


def test_a_long_curve_with_slow_noise_has_the_white_noise_of_a_point():
    t = np.linspace(0, 0.3, 9000)
    F, cycles = waves(t)
    rng = np.random.default_rng(6)
    found = strength(t, rng.normal(0, 1e-3, 9000) + F @ (rng.normal(size=len(cycles)) * 5e-4 / cycles), np.vander(t, 3))
    assert found[0] == pytest.approx(5e-4, rel=0.4) and found[2] == pytest.approx(1e-3, rel=0.05)


def test_a_run_gives_transitfit_the_noise_it_measured(tmp_path, monkeypatch):
    import inspect

    import firefly.retrieval as retrieval
    monkeypatch.chdir(tmp_path)
    config = FitConfig(mission='jwst', correlated_noise=True)
    config.resolve()
    r, seen = Retrieval('X b', config), []
    os.makedirs(r.exo_folder, exist_ok=True)

    def stands_in(*args, **kwargs):
        import transitfit.retriever as retriever
        seen.append((retriever.LikelihoodCalculator is correlated.Correlated, len(correlated.settings())))
    monkeypatch.setattr(retrieval, 'run_retrieval', stands_in)
    r.host_T, r.host_logg, r.host_z, r.host_r = (5000, 100), (4.5, 0.1), (0., 0.1), (1., 0.1)
    for r.slow_curves in ([], known([curve()])):
        r.run_transitfit('filters.csv')
    assert seen == [(False, 0), (True, 1)]
    source = inspect.getsource(Retrieval.run)
    assert source.index('self.check_points(') < source.index('self.slow_curves = self.measure_noise(') < source.index('self.fit(')
