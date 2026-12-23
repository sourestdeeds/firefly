"""ADR 0053: is the period changing? On the published times of the one planet that is known to decay and of one that does not."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly import period_change
from firefly.analysis.period_change import CHANGING, CONSTANT, POSSIBLE

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('check_period_change', HERE.parent / 'validation' / 'timing' / 'check_period_change.py')
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)
TIMES = check.read(HERE / 'fixtures' / 'transit_times' / 'ivshina_winn_wasp12b_wasp43b.csv')


def test_wasp_12_b_decays_at_the_published_rate_and_wasp_43_b_does_not():
    r = period_change(*TIMES['WASP-012'])
    assert r.grade == CHANGING and abs(r.rate + 29.81) < 3 * np.hypot(r.rate_error, 0.94) and r.robust > 30
    assert 'is changing: -29.0 +- 2.8 ms per year' in r.sentence()
    r = period_change(*TIMES['WASP-043'])
    assert r.grade == CONSTANT and abs(r.rate) < 3 * r.rate_error and 'is constant' in r.sentence()
    assert r.P == pytest.approx(0.81347405, abs=1e-7)


def orbit(n=40, rate=0., noise=20 / 86400, seed=0):
    """Times over `n` epochs of a planet of 1 day whose period changes by `rate` ms a year."""
    e = np.arange(n) * 40
    per_epoch = rate / (365.25 * 86400 * 1000)
    return e, 2458000. + e + per_epoch / 2 * e ** 2 + np.random.default_rng(seed).normal(0, noise, n), np.full(n, noise)


def test_the_rate_put_in_comes_out():
    e, t, s = orbit(rate=-400.)
    r = period_change(e, t, s)
    assert r.grade == CHANGING and abs(r.rate + 400) < 3 * r.rate_error and r.rate_error < 80
    later = period_change(e + 100000, t, s)
    assert later.rate == pytest.approx(r.rate, rel=1e-6) and later.robust == pytest.approx(r.robust, rel=1e-6)      # whatever the orbits are counted from


def test_constant_orbits_raise_no_alarm_nor_does_one_wrong_time_with_a_small_error():
    grades = [period_change(*orbit(seed=k)).grade for k in range(200)]
    assert CHANGING not in grades and grades.count(POSSIBLE) <= 2
    for k in range(20):
        e, t, s = orbit(seed=k)
        t[-1] += 5 / 1440
        s[-1] /= 10
        r = period_change(e, t, s)
        assert r.grade != CHANGING and r.delta_bic > 30                # the nominal comparison is fooled


def test_errors_that_are_too_small_are_scaled_and_too_large_ones_are_not():
    e, t, s = orbit()
    small, large = period_change(e, t, s / 3), period_change(e, t, s * 3)
    assert 2.4 < small.scale < 3.6 and small.rate_error == pytest.approx(period_change(e, t, s).rate_error, rel=0.25) and large.scale == 1


def test_the_time_that_makes_the_case_is_named():
    e, t, s = orbit(n=12)
    t[-1] += 20 / 1440
    s[:] = 1 / 1440
    r = period_change(e, t, s)
    assert r.grade == CONSTANT and (not r.influential or r.influential[0] == 11)


@pytest.mark.parametrize('bad', [([0, 1, 2], [0., 1., 2.], [.1] * 3), ([0, 0, 0, 1, 1], [0., 0., 0., 1., 1.], [.1] * 5), ([0, 1, 2, 3, 4], [0., 1., 2., 3., np.nan], [.1] * 5),
                                 ([0, 1, 2, 3, 4], [0., 1., 2., 3., 4.], [.1, .1, 0., .1, .1]), ([0, 1, 2, 3], [0., 1., 2., 3., 4.], [.1] * 5)])
def test_what_cannot_be_answered_is_refused(bad):
    with pytest.raises(ValueError):
        period_change(*bad)


def run(tmp_path, rate, n=40):
    from firefly.retrieval import MultiRetrieval
    e, t, s = orbit(n=n, rate=rate)
    rows = [dict(label=f'c{i}', epoch=int(a), time=b, error=c, kept=True, note='') for i, (a, b, c) in enumerate(zip(e, t, s))] + [dict(label='x', epoch=None, time=None, error=None, kept=False, note='gap')]
    MultiRetrieval.keep_mid_times(SimpleNamespace(exo_folder=str(tmp_path / 'X b')), SimpleNamespace(rows=rows))
    return pd.read_csv(tmp_path / 'X b' / 'mid_times.csv')


def test_a_run_keeps_its_times_and_speaks_only_of_a_change(tmp_path, capsys):
    assert len(run(tmp_path, 0.)) == 40 and capsys.readouterr().out == ''
    run(tmp_path, -400.)
    assert 'The period is changing' in ' '.join(capsys.readouterr().out.split())
    assert len(run(tmp_path, -400., n=3)) == 3 and capsys.readouterr().out == ''            # too few to tell


def test_a_failure_there_never_stops_a_run(tmp_path, capsys):
    from firefly.retrieval import MultiRetrieval
    MultiRetrieval.keep_mid_times(SimpleNamespace(exo_folder='/dev/null/x'), SimpleNamespace(rows=[dict(label='a', epoch=1, time=1., error=.1, kept=True, note='')]))
    assert 'Unable to test the transit times for a changing period' in ' '.join(capsys.readouterr().out.split())
