"""
ExoClock as the default ephemeris, with the guard (ADR 0025), on real ExoClock and NASA entries
(tests/fixtures/exoclock_planets_excerpt.json, nasa_ephemeris_rows.csv, nasa_eccentricity_rows.csv) and the real
WASP-43 b TESS curves of tests/fixtures. No network. The timings given to the guard in a few tests are synthetic:
they are built from the real ephemerides, with noise, to stand for a planet whose data follow one archive.
"""
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import firefly.prior.archive as A
from firefly.prior import ephemeris_source as E
from firefly.config import FitConfig
from firefly.prior.builder import PriorBuilder
from firefly.retrieval import Retrieval

FIX = Path(__file__).parent / 'fixtures'
EXO = json.load(open(FIX / 'exoclock_planets_excerpt.json'))
NASA = pd.concat([pd.read_csv(FIX / 'nasa_ephemeris_rows.csv'), pd.read_csv(FIX / 'nasa_eccentricity_rows.csv')],
                 ignore_index=True)
T_2024 = 2460500.0            # August 2024, inside the TESS sectors of the forward test


@pytest.fixture(autouse=True)
def exoclock_is_never_stale(monkeypatch):
    """These tests are of ADR 0025. ExoClock's error grows with the date, and past 10 minutes NASA's ephemeris is used outright (ADR 0058, tests/test_stale_exoclock.py)."""
    monkeypatch.setattr(E, 'STALE_MINUTES', np.inf)


def catalog(exoclock=True):
    c = A.ArchiveCatalog()
    c.nasa = NASA
    c.exoclock = A.exoclock_frame(EXO) if exoclock else None
    return c


def builder_catalog(exoclock=True):
    c = catalog(exoclock)
    return SimpleNamespace(nasa=NASA, eu=NASA, org=NASA, oec=NASA, spearnet=NASA, spearnet_uncoupled=NASA.iloc[:0],
                           tic=lambda n: 'N/A', exoclock_row=c.exoclock_row, exoclock=c.exoclock)


# ---- the ExoClock table ------------------------------------------------------------------------------------------
def test_the_json_becomes_the_columns_firefly_reads():
    frame = A.exoclock_frame(EXO)
    assert list(frame.columns) == A.EXOCLOCK_COLUMNS and len(frame) == 7
    row = frame[frame.key == 'hatp26b'].iloc[0]
    assert (row.t0, row.P, row.P_err, row.ref) == (2457197.474633, 4.2345013, 3.2e-07, 'OSF.IO')


def test_an_entry_without_a_positive_period_or_error_is_left_out():
    bad = json.loads(json.dumps(EXO))
    bad['HAT-P-26b']['ephem_period_e1'] = 0
    del bad['GJ436b']['ephem_mid_time_e1']
    bad['TOI-640b']['ephem_period'] = -1
    assert set(A.exoclock_frame(bad).key) == {'hatp17b', 'hatp18b', 'wasp43b', 'tres2b'}


def test_names_are_matched_across_the_archives():
    c = catalog()
    assert A.planet_key('TrES-2 b') == A.planet_key('TrES-2b') == 'tres2b'
    assert c.exoclock_row('TrES-2 b')['P'] == pytest.approx(2.470613387)
    assert c.exoclock_row('HIP 63242 b') is None
    assert catalog(exoclock=False).exoclock_row('TrES-2 b') is None


# ---- which ephemeris is the default ------------------------------------------------------------------------------------
def test_exoclock_is_the_default_and_nasa_the_other():
    default, other, note = E.candidates('HAT-P-26 b', catalog())
    assert (default.source, other.source) == ('ExoClock', 'NASA')
    assert default.P == 4.2345013 and 'Kokori et al. 2025' in note and '2511.14407' in note
    assert other.P == pytest.approx(4.23452) and other.P_err == pytest.approx(1.5e-5)


def test_nasa_alone_when_asked_or_when_exoclock_has_no_entry():
    default, other, note = E.candidates('HAT-P-26 b', catalog(), 'nasa')
    assert (default.source, other) == ('NASA', None)
    default, other, note = E.candidates('TOI-3457 b', catalog())
    assert (default.source, other) == ('NASA', None) and 'ExoClock has no entry' in note
    assert E.candidates('HIP 63242 b', catalog())[0] is None            # a radial-velocity planet: no mid-time anywhere
    default, other, _ = E.candidates('HAT-P-26 b', catalog(), 'exoclock')
    assert (default.source, other) == ('ExoClock', None)                 # never switches
    default, other, note = E.candidates('HAT-P-26 b', catalog(exoclock=False))
    assert (default.source, other) == ('NASA', None)                     # ExoClock unavailable
    assert 'ExoClock table is unavailable' in note and 'no entry' not in note   # not the same as having no entry


def test_a_planet_in_neither_archive_has_no_ephemeris():
    assert E.candidates('No Such Planet b', catalog())[0] is None


def test_the_period_width_is_the_stated_error_inflated_by_what_was_measured():
    exo = E.candidates('HAT-P-26 b', catalog())[0]
    nasa = E.candidates('HAT-P-26 b', catalog(), 'nasa')[0]
    assert exo.period_width() == pytest.approx(2.05 * 3.2e-07)
    assert nasa.period_width() == pytest.approx(1.5e-5)                  # NASA's errors are used as stated


# ---- the prior builder starts from it ------------------------------------------------------------------------------------------
def priors_of(name, **kw):
    b = PriorBuilder(name, archive='nasa', catalog=builder_catalog(kw.pop('exoclock', True)), **kw)
    summary = b.build()
    return b, summary.set_index('Parameter')['Input A'].to_dict()


def test_the_priors_start_from_exoclocks_period_and_mid_time(capsys):
    b, p = priors_of('HAT-P-26 b')
    assert (b.P, b.t0) == (4.2345013, 2457197.474633)
    assert float(p['P']) == pytest.approx(4.2345013) and float(p['t0']) == pytest.approx(2457197.474633)
    assert 'Ephemeris from ExoClock' in capsys.readouterr().out and 'ExoClock' in b.ephemeris_note


@pytest.mark.parametrize('kw', [dict(ephemeris='nasa'), dict(exoclock=False)])
def test_asking_for_nasa_or_losing_exoclock_gives_the_archive_values_as_before(kw):
    b, p = priors_of('HAT-P-26 b', **kw)
    assert b.P == pytest.approx(4.23452) and b.t0 == pytest.approx(2456901.059458, abs=1e-5)


def test_a_planet_exoclock_lacks_keeps_nasas_values(capsys):
    b, _ = priors_of('TOI-3457 b')
    assert 'ExoClock has no entry' in capsys.readouterr().out
    assert b.P == NASA[NASA.pl_name == 'TOI-3457 b'].pl_orbper.iloc[0]


def test_other_archives_are_not_touched():
    c = builder_catalog()
    b = PriorBuilder('HAT-P-26 b', archive='eu', catalog=c, fit_eccentricity=True)
    b.build()
    assert b.P == pytest.approx(4.23452) and b.ephemeris_note == ''


# ---- do the two archives disagree, at the data? --------------------------------------------------------------------------------
def pair(name):
    default, other, _ = E.candidates(name, catalog())
    return default, other


@pytest.mark.parametrize('name, differ, minutes', [('HAT-P-26 b', False, 22.8),    # 0.2 inflated sigma
                                                   ('TOI-640 b', False, 26.4),     # 2.1: not beyond 3
                                                   ('GJ 436 b', True, 47.7)])      # 4.9
def test_real_pairs_at_a_2024_epoch(name, differ, minutes):
    d, o = pair(name)
    flag, gap, sigma = E.disagree(d, o, T_2024)
    assert flag is differ and gap == pytest.approx(minutes, abs=0.5)


def test_predictions_more_than_three_days_apart_are_different_transits_and_are_not_compared():
    d, o = pair('HAT-P-17 b')                         # a 10.3 day period: half of it is 5 days
    far = E.Ephemeris('NASA', o.t0 + 4.0, o.t0_err, o.P, o.P_err)
    flag, gap, sigma = E.disagree(d, far, T_2024)
    assert flag is False and np.isinf(sigma)


# ---- the guard ---------------------------------------------------------------------------------------------------------
def timings_following(source, other, n=4, error_min=2.0, seed=3):
    """n curves of a planet whose data follow `source` (noise in minutes), as (mid-time, error) in days."""
    rng = np.random.default_rng(seed)
    times = [T_2024 + 20 * i * source.P / 20 + 0.0 for i in range(n)]
    return [(source.nearest(t)[0] + rng.normal(0, error_min) / 1440, error_min / 1440) for t in times]


def test_data_that_follow_nasa_switch_the_default_to_nasa():
    d, o = pair('GJ 436 b')
    chosen, info = E.choose(d, o, timings_following(o, d))
    assert chosen.source == 'NASA' and info['branch'] == 'the data favour the other archive'
    assert abs(info['offset_other_min']) < abs(info['offset_default_min']) - 3 * info['se_min']


def test_data_that_follow_exoclock_keep_it():
    d, o = pair('GJ 436 b')
    chosen, info = E.choose(d, o, timings_following(d, o))
    assert chosen.source == 'ExoClock' and 'do not favour' in info['branch']


def test_data_between_the_two_do_not_favour_either_by_the_margin():
    d, o = pair('GJ 436 b')
    mid = [(0.5 * (d.nearest(t)[0] + o.nearest(t)[0]), 5 / 1440) for t in (T_2024, T_2024 + 9, T_2024 + 20)]
    assert E.choose(d, o, mid)[0].source == 'ExoClock'


def test_one_timed_curve_cannot_switch_anything():
    d, o = pair('GJ 436 b')
    chosen, info = E.choose(d, o, timings_following(o, d, n=1))
    assert chosen.source == 'ExoClock' and 'only 1 curves timed' in info['branch']
    assert E.choose(d, None, [])[0].source == 'ExoClock'


# ---- in the pipeline, on the real WASP-43 b TESS curves --------------------------------------------------------------------------
def wasp43_run(monkeypatch, tmp_path, ephemerides, mode='auto'):
    import importlib.util
    spec = importlib.util.spec_from_file_location('t_eph', Path(__file__).parent / 'test_ephemeris.py')
    t = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(t)
    monkeypatch.chdir(tmp_path)
    run = Retrieval('x', FitConfig(mission='tess', ephemeris_source=mode))
    default = ephemerides[0]
    run.t0, run.P, run.t14, run.host_r = default.t0, default.P, t.WASP43['t14'], (t.WASP43['host_r'], 0.05)
    run.ephemerides, run._chosen_ephemeris = ephemerides, None
    paths = sorted((FIX / 'wasp43b_tess').glob('transit_*.csv'))
    curves = SimpleNamespace(paths=[str(p) for p in paths], meta={})
    pr = pd.DataFrame([['P', 'gaussian', default.P, 1e-3 * default.P, ''],
                       ['t0', 'gaussian', default.t0, 7e-3, ''],
                       ['a', 'gaussian', *t.WASP43['priors'].iloc[0, [1, 2]], ''],
                       ['inc', 'gaussian', *t.WASP43['priors'].iloc[1, [1, 2]], ''],
                       ['rp', 'uniform', *t.WASP43['priors'].iloc[2, [1, 2]], 0]],
                      columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter'])
    return run, curves, pr


def wasp43_pair():
    d, o, _ = E.candidates('WASP-43 b', catalog())
    return d, o


def test_the_pipeline_sets_the_period_width_from_exoclocks_inflated_error(monkeypatch, tmp_path, capsys):
    d, o = wasp43_pair()
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (d, o))
    run.config.data_ephemeris = False                    # the archive's prior alone
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'the ExoClock error increased by a factor of 2.05' in out
    row = pr[pr.Parameter == 'P'].iloc[0]
    assert row.Input_A == d.P and float(row.Input_B) == pytest.approx(max(2.05 * d.P_err, 1e-7))
    assert run._chosen_ephemeris.source == 'ExoClock'


def test_a_stale_exoclock_is_replaced_by_nasa_when_the_real_curves_say_so(monkeypatch, tmp_path, capsys):
    d, o = wasp43_pair()
    # the real data follow the archives within minutes; make ExoClock's t0 stale by 3 hours (a simulation of the
    # case the guard is for) and the real curves must pull the choice to NASA
    stale = E.Ephemeris('ExoClock', d.t0 + 3 / 24, d.t0_err, d.P, d.P_err, d.ref)
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (stale, o))
    run.config.data_ephemeris = False
    run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'differ by' in out and 'The data favour the other archive' in out and 'NASA is used' in out
    assert run._chosen_ephemeris.source == 'NASA' and run.P == o.P


def test_when_the_archives_agree_the_pipeline_keeps_exoclock_without_timing(monkeypatch, tmp_path, capsys):
    d, o = wasp43_pair()
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (d, o))
    run.config.data_ephemeris = False
    called = []
    monkeypatch.setattr(run, 'guard_timings', lambda *a, **k: called.append(True) or [])
    run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert not called and 'ExoClock is used' in out and run._chosen_ephemeris.source == 'ExoClock'


def test_a_failure_in_the_guard_keeps_the_default_and_says_so(monkeypatch, tmp_path, capsys):
    d, o = wasp43_pair()
    stale = E.Ephemeris('ExoClock', d.t0 + 3 / 24, d.t0_err, d.P, d.P_err, d.ref)
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (stale, o))
    run.config.data_ephemeris = False
    def boom(*a, **k):
        raise ValueError('a curve that cannot be read')
    monkeypatch.setattr(run, 'guard_timings', boom)
    run.centre_ephemeris(pr, curves)                      # must not raise
    out = capsys.readouterr().out
    assert 'Unable to compare the ephemerides' in out and 'a curve that cannot be read' in out
    assert run._chosen_ephemeris.source == 'ExoClock'


def test_nothing_changes_for_a_fit_that_does_not_use_the_nasa_archive(monkeypatch, tmp_path):
    d, o = wasp43_pair()
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (d, o))
    run.ephemerides = None
    run.config.data_ephemeris = False
    assert run.choose_ephemeris(pr, curves, 2459700.0) is None


def test_the_setting_is_checked_and_written_to_variables(monkeypatch):
    with pytest.raises(ValueError, match='ephemeris_source'):
        FitConfig(ephemeris_source='gaia').resolve()
    assert FitConfig().ephemeris_source == 'auto'


# ---- NASA without errors, an existing priors file, and the data's period (the advisor's review) ----------------------
def test_nasa_without_errors_is_not_offered_as_the_fallback():
    c = catalog()
    c.nasa = NASA.copy()
    c.nasa.loc[c.nasa.pl_name == 'GJ 436 b', 'pl_orbpererr1'] = np.nan
    default, other, _ = E.candidates('GJ 436 b', c)
    assert default.source == 'ExoClock' and other is None            # so the guard cannot switch to it and fix P


def test_two_archives_that_cannot_be_compared_do_not_disagree():
    d = E.Ephemeris('ExoClock', 2457000.0, 1e-4, 2.5, 1e-7)
    o = E.Ephemeris('NASA', 2457000.0 + 0.1, np.nan, 2.5, np.nan)
    flag, gap, sigma = E.disagree(d, o, 2457100.0)
    assert flag is False and np.isnan(sigma)


def test_an_existing_priors_file_is_used_as_it_is_and_says_so(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'firefly_runs' / 'HAT-P-26 b').mkdir(parents=True)
    path = tmp_path / 'firefly_runs' / 'HAT-P-26 b' / 'HAT-P-26 b Priors.csv'
    b = PriorBuilder('HAT-P-26 b', archive='nasa', catalog=builder_catalog(), fit_eccentricity=True)
    b.build(save=True)
    assert path.exists() and 'already exists' not in b.ephemeris_note             # a new file: nothing to say
    again = PriorBuilder('HAT-P-26 b', archive='nasa', catalog=builder_catalog(), fit_eccentricity=True)
    again.build(save=True)
    assert 'already exists, so it is used with its own period and t0' in again.ephemeris_note


@pytest.mark.parametrize('rule, replaced', [('compare', False), ('always', True)])
def test_the_data_period_rule_is_one_named_constant(monkeypatch, tmp_path, capsys, rule, replaced):
    monkeypatch.setattr(E, 'DATA_PERIOD_RULE', rule)
    d, o = wasp43_pair()
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (d, o))
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert ('Priors on P and t0 centred on the ephemeris from the data' in out) is replaced


def test_the_guard_does_not_time_the_curves_of_a_mission_that_says_they_cannot_be_timed(monkeypatch, tmp_path):
    """ADR 0032: the guard used to find HST curves by the string 'wfc3' in extra_models; it reads the curve's `timed`."""
    import numpy as np
    from firefly import retrieval
    d, o = wasp43_pair()
    run, curves, pr = wasp43_run(monkeypatch, tmp_path, (d, o))
    skipped = curves.paths[0]
    curves.meta[skipped] = {'timed': False, 'detrending': 0}          # detrending 0 is the run's own model, not the HST one
    seen = []
    real = retrieval.ephemeris.fit_midtime

    def spy(t, f, e, *args, **kwargs):
        seen.append(float(np.mean(t)))
        return real(t, f, e, *args, **kwargs)
    monkeypatch.setattr(retrieval.ephemeris, 'fit_midtime', spy)
    run.guard_timings(pr, curves, d, o)
    from pandas import read_csv
    assert float(read_csv(skipped).Time.median()) not in [round(x, 12) for x in seen] and seen          # others were timed
    assert all(abs(x - float(read_csv(skipped).Time.mean())) > 0.5 for x in seen)
