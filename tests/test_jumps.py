"""ADR 0077: sudden jumps in the residuals of a JWST light curve."""
import types

import numpy as np
import pandas as pd
import pytest

from firefly.analysis import jumps
from firefly.config import FitConfig
from firefly.missions import MISSIONS
from firefly.retrieval import MultiRetrieval

MINUTE = 1 / 1440


def curve(n=500, step=0., at=300, noise=1e-4, seed=0, cadence=1.):
    t = 2459800. + np.arange(n) * cadence * MINUTE
    return t, np.random.default_rng(seed).normal(0, noise, n) + np.where(np.arange(n) >= at, step, 0.)


def test_a_step_is_found_between_the_right_exposures_with_its_size():
    t, r = curve(step=3e-4)
    found, = jumps.find(t, r)
    assert found['time'] == pytest.approx(t[299] + 0.5 * MINUTE, abs=2 * MINUTE) and found['size'] == pytest.approx(3e-4, abs=8e-5)
    assert found['error'] == pytest.approx(1e-4 * (2 / 10) ** 0.5, rel=0.2) and found['sigma'] == pytest.approx(found['size'] / found['error'])
    down, = jumps.find(t, -r)
    assert down['size'] == -found['size']


def test_the_error_of_noise_free_neighbours_is_not_too_small():
    size, errors = [], []
    for s in range(200):
        _, d, e = jumps.differences(*curve(n=30, seed=s))                          # so few that their own spread is often too small by chance
        size.append(d[0]), errors.append(e)
    assert np.std(size) == pytest.approx(1e-4 * (2 / 10) ** 0.5, rel=0.15) and min(errors) > 0.6 * np.std(size)
    assert np.median([jumps.differences(*curve(seed=s))[2] for s in range(50)]) == pytest.approx(1e-4 * (2 / 10) ** 0.5, rel=0.1)


def test_white_noise_rarely_has_one():
    assert sum(bool(jumps.find(*curve(seed=s))) for s in range(300)) <= 6


def test_steps_of_seven_errors_are_nearly_all_found_and_two_are_two():
    error = 1e-4 * (2 / 10) ** 0.5
    assert np.mean([bool(jumps.find(*curve(step=7 * error, seed=s))) for s in range(200)]) > 0.9
    t, r = curve(step=5e-4, at=150)
    r += np.where(np.arange(500) >= 350, -5e-4, 0)
    assert [np.sign(j['size']) for j in jumps.find(t, r)] == [1, -1]


def test_a_slow_trend_and_noise_that_lines_up_are_no_jump():
    t, r = curve()
    assert not jumps.find(t, r + 2e-3 * np.linspace(-1, 1, 500) ** 2)
    slow = np.convolve(np.random.default_rng(3).normal(0, 1e-3, 520), np.ones(21) / 21, 'valid')
    white = np.std(np.diff(r)) / 2 ** 0.5 * (2 / 10) ** 0.5
    assert jumps.differences(t, r + slow)[2] > 2 * white                           # its own spread sets the error


def test_nothing_is_said_across_a_pause_or_of_a_short_curve():
    t, r = curve(step=5e-4)
    t = t + np.where(np.arange(500) >= 300, 60 * MINUTE, 0)                        # the step falls in a pause
    assert not jumps.find(t, r) and len(jumps.differences(t, r)[0])
    for n in (0, 5, 20):
        assert jumps.find(t[:n], r[:n]) == []


def test_ten_minutes_are_compared_whatever_the_cadence_and_eight_points_at_least():
    t, r = curve(n=3000, step=1e-4, at=1500, cadence=0.1)                          # 100 points on each side: a step as large as the noise of a point
    assert len(jumps.find(t, r)) == 1
    at, _, _ = jumps.differences(*curve(cadence=5.))
    assert at[0] == 8 and jumps.differences(*curve())[0][0] == 10
    assert 1 <= len(jumps.find(*curve(step=1e-3, cadence=40.))) < 20              # exposures further apart than what is compared: the search still ends


def fitted(tmp_path, monkeypatch, names=('tess', 'jwst'), step=5e-4, wrong=False, at=360):
    monkeypatch.chdir(tmp_path)
    folder = tmp_path / 'firefly' / 'X b' / 'fitted_lightcurves'
    folder.mkdir(parents=True)
    for i, name in enumerate(names):
        t, r = curve(step=step, at=at)
        phase = (np.arange(500) - 240) * MINUTE / 4. % 1                           # the middle of the transit at point 240, before 0 as 0.9...
        model = 1 - 0.01 * (np.abs(np.arange(500) - 240) < 60)
        pd.DataFrame({'Time': t, 'Phase': phase, 'Normalised flux': 1 if wrong else model + r, 'Flux uncertainty': 1e-4, ('x' if wrong else 'Best fit curve'): model}).to_csv(folder / f't0_f{i}_e{i + 4}_detrended.csv', index=False)
    config = FitConfig(mission=list(names))
    config.resolve()
    r = MultiRetrieval('X b', config)
    monkeypatch.setattr(r, 'fitted_period', lambda: 4.)
    r.check_jumps([f'{n.upper()} label' for n in names], [types.SimpleNamespace(jumps=MISSIONS[n].jumps) for n in names])
    return tmp_path / 'firefly' / 'X b' / 'jumps.csv'


def test_a_jwst_filter_with_a_jump_is_named_with_its_size_and_time(tmp_path, monkeypatch, capsys):
    table = pd.read_csv(fitted(tmp_path, monkeypatch))
    out = ' '.join(capsys.readouterr().out.split())
    assert list(table) == ['filter', 'epoch', 'time', 'hours', 'size', 'error', 'sigma', 'edge'] and len(table) == 1 and not table.edge[0] and table['filter'][0] == 1 and table.epoch[0] == 5
    assert table.hours[0] == pytest.approx(2., abs=0.05)
    assert out.startswith('Warning: JWST label has 1 sudden jump in its residuals (+') and 'ppm at +' in out and 'TESS label' not in out


def test_a_difference_at_the_edge_of_the_transit_is_blamed_on_the_model(tmp_path, monkeypatch, capsys):
    assert pd.read_csv(fitted(tmp_path, monkeypatch, at=182)).edge[0]                     # the model starts its transit at point 181
    out = ' '.join(capsys.readouterr().out.split())
    assert out.startswith('Warning: JWST label does not follow the model at the start or end of the transit (+') and 'sudden jump' not in out
    t = np.arange(100.) * MINUTE
    assert jumps.at_edge(t, np.where(t > 50 * MINUTE, 0.99, 1.), 55 * MINUTE) and not jumps.at_edge(t, np.where(t > 50 * MINUTE, 0.99, 1.), 70 * MINUTE)


def test_a_jump_before_the_middle_of_the_transit_has_a_negative_time(tmp_path, monkeypatch, capsys):
    assert pd.read_csv(fitted(tmp_path, monkeypatch, at=120)).hours[0] == pytest.approx(-2., abs=0.05) and ' ppm at -' in ' '.join(capsys.readouterr().out.split())


def test_nothing_is_said_without_a_jump_or_without_jwst_and_a_failure_is_a_line(tmp_path, monkeypatch, capsys):
    for n, case in enumerate((dict(step=0.), dict(names=('tess',)))):
        (tmp_path / str(n)).mkdir()
        assert not fitted(tmp_path / str(n), monkeypatch, **case).exists() and capsys.readouterr().out == ''
    (tmp_path / 'c').mkdir()
    fitted(tmp_path / 'c', monkeypatch, wrong=True)
    assert 'Unable to look for jumps in the lightcurves (KeyError' in capsys.readouterr().out


def test_only_jwst_is_searched_and_after_every_fit():
    import inspect
    assert [n for n, m in MISSIONS.items() if m.jumps] == ['jwst']
    source = inspect.getsource(MultiRetrieval.run)
    assert source.index('self.fit(') < source.index('self.check_jumps(labels, owners)') < source.index('self.post_process(')
