"""ADR 0060: the transit is looked for, in the uncut light curves, when the ephemeris is too uncertain to say when it is."""
import math

import numpy as np
import pandas as pd
import pytest

from firefly.analysis import find
from firefly.analysis.ephemeris import transit_shape
from firefly.analysis.fast_fit import transit_flux
from firefly.analysis.find import look
from firefly.analysis.preflight import contacts
from firefly.config import FitConfig
from firefly.prior.ephemeris_source import Ephemeris
from firefly.retrieval import Retrieval
from firefly.utils.constants import AU_IN_SOLAR_RADII

P, T0, A, INC, RP = 3.0, 2460000.7, 10.0, 88.5, 0.02                 # 400 ppm: no single transit stands out against 600 ppm of scatter
T14 = contacts(transit_shape(P, RP, A, INC))


def sector(late=0., depth=1., days=27, start=2460000., seed=1, sigma=6e-4):
    '''A light curve whose transits are `late` minutes after T0 + n P.'''
    t = np.arange(start, start + days, 2 / 1440)
    phase = (t - T0 - late / 1440 + P / 2) % P - P / 2
    dip = 1 - transit_flux(phase, P, RP, A, INC, (0.35, 0.25))
    return t, 1e4 * (1 - depth * dip + sigma * np.random.default_rng(seed).normal(size=t.size) + 1e-4 * np.sin(t)), np.full(t.size, 1e4 * sigma)


@pytest.mark.parametrize('late', [-400., -37., 90., 700.])
def test_a_transit_at_another_time_is_found(late):
    found = look([sector(late)], T0, P, 300., RP, A, INC, .25, 2.25)
    assert found.accepted and found.offset == pytest.approx(late, abs=8) and abs(found.offset - late) < 5 * found.error and found.snr > found.before + 3 and found.depth == pytest.approx(1, abs=.25)


def test_two_light_curves_add_up():
    one, two = (look(s, T0, P, 100., RP, A, INC) for s in ([sector(60)], [sector(60), sector(60, start=2460700., seed=2)]))
    assert two.snr == pytest.approx(one.snr * math.sqrt(2), rel=0.2)


def test_no_transit_is_not_found():
    assert not any(look([sector(depth=0., seed=s)], T0, P, 300., RP, A, INC, .25, 2.25).accepted for s in range(6))


def test_a_known_time_is_not_searched_and_the_right_one_is_not_moved():
    assert look([sector(60)], T0, P, 0.24 * T14, RP, A, INC) is None and look([sector(60)], T0, P, 0.26 * T14, RP, A, INC) is not None
    assert look([sector(60)], T0, P, math.nan, RP, A, INC) is None and look([sector()], T0, P, 100., RP, A, 60.) is None
    found = look([sector(2.)], T0, P, 100., RP, A, INC)                   # two minutes late: nothing is gained
    assert not found.accepted and found.before > 7.1


def test_how_far_is_searched():
    assert look([sector()], T0, P, 100., RP, A, INC).reach == 300 and look([sector()], T0, P, 1e6, RP, A, INC).reach == pytest.approx(0.45 * P * 1440)
    assert not look([sector(400.)], T0, P, 100., RP, A, INC).accepted           # it is beyond the range


def test_a_dip_that_the_prior_cannot_reach_is_not_the_planet():
    assert not look([sector(90., depth=8.)], T0, P, 100., RP, A, INC, .25, 2.25).accepted and look([sector(90., depth=8.)], T0, P, 100., RP, A, INC).accepted


def test_missing_values_and_disorder_do_not_matter():
    t, f, e = sector(90.)
    f[::50] = np.nan
    mixed = np.random.default_rng(0).permutation(t.size)
    good = np.isfinite(f)
    assert look([(t[mixed], f[mixed], e[mixed])], T0, P, 100., RP, A, INC).snr == pytest.approx(look([(t[good], f[good], e[good])], T0, P, 100., RP, A, INC).snr, rel=1e-9)


def run(tmp_path, monkeypatch, late=0., depth=1., eph=None, **settings):
    '''find_transit of a TESS run whose ephemeris was 2 minutes good a thousand orbits ago: (run, what it returned, the priors after it).'''
    monkeypatch.chdir(tmp_path)
    config = FitConfig(**settings)
    config.resolve()
    r = Retrieval('X b', config)
    r.host_r, r.P = (1.0, 0.05), P
    r.ephemerides = (eph or Ephemeris('ExoClock', T0 - 1000 * P, 1e-3, P, 3e-5), Ephemeris('NASA', T0, 1e-3, P, 1e-3))
    r.t0 = r.ephemerides[0].t0
    (tmp_path / r.exo_folder).mkdir(parents=True)
    a = A / AU_IN_SOLAR_RADII
    pd.DataFrame([['P', 'gaussian', P, P * 1e-3, None], ['t0', 'gaussian', r.t0, .007, None], ['a', 'gaussian', a, a * .2, None], ['inc', 'gaussian', INC, 17., None], ['rp', 'uniform', RP / 2, RP * 1.5, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(r.priors_csv, index=False)
    t, f, e = sector(late, depth)
    pd.DataFrame({'Time': t, 'Flux': f, 'Flux err': e}).to_csv(tmp_path / 's.csv', index=False)
    return r, r.find_transit([str(tmp_path / 's.csv')]), pd.read_csv(r.priors_csv).set_index('Parameter')


def test_a_run_moves_its_ephemeris_to_the_transit_and_to_the_data(tmp_path, monkeypatch, capsys):
    r, found, pr = run(tmp_path, monkeypatch, late=75.)
    out = ' '.join(capsys.readouterr().out.split())
    assert found.accepted and 'The predicted time of the transit is uncertain by 89 min' in out
    assert 'later than predicted' in out and 'so t0 has been moved' in out
    away = (r.t0 - T0 - 75 / 1440 + P / 2) % P - P / 2
    assert abs(away) * 1440 < 8 and 2460000 < r.t0 < 2460027                # the epoch is in the data, so that the period's error does not add up to it
    chosen, other = r.ephemerides
    assert chosen.t0 == r.t0 == pytest.approx(float(pr.loc['t0', 'Input_A'])) and other is None and chosen.P == P and chosen.P_err == 3e-5
    assert float(pr.loc['t0', 'Input_B']) * 1440 == pytest.approx(max(T14 / 10, 5 * found.error), rel=1e-3) and float(pr.loc['P', 'Input_B']) == pytest.approx(P * 1e-3)


def test_a_run_that_finds_nothing_keeps_its_ephemeris(tmp_path, monkeypatch, capsys):
    r, found, pr = run(tmp_path, monkeypatch, depth=0.)
    out = ' '.join(capsys.readouterr().out.split())
    assert not found.accepted and r.t0 == T0 - 1000 * P == float(pr.loc['t0', 'Input_A']) and r.ephemerides[1] is not None and 'so the ephemeris is unchanged' in out


@pytest.mark.parametrize('case', [dict(edit_priors=True), dict(fit_ttv=True), dict(eph=Ephemeris('ExoClock', T0, 1e-3, P, 1e-8)), dict(eph=Ephemeris('NASA', T0, np.nan, P, np.nan))])
def test_when_nothing_is_searched_nothing_is_said(tmp_path, monkeypatch, capsys, case):
    r, found, pr = run(tmp_path, monkeypatch, late=75., **case)
    assert found is None and capsys.readouterr().out == '' and r.t0 == r.ephemerides[0].t0


def test_a_failure_keeps_the_ephemeris(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(find, 'look', lambda *a: 1 / 0)
    r, found, _ = run(tmp_path, monkeypatch, late=75.)
    assert found is None and 'Unable to search for the transit (ZeroDivisionError' in capsys.readouterr().out and r.t0 == T0 - 1000 * P
