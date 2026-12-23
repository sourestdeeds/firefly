"""Choosing TransitFit's fitting mode so that 'folded' is only used where it can work (ADR 0010)."""
import pytest

from firefly import retrieval
from firefly.config import FitConfig
from firefly.curves import CurveSet
from firefly.retrieval import MultiRetrieval


def run_with(counts, **kw):
    """A MultiRetrieval whose curves are `counts` per filter."""
    run = MultiRetrieval('WASP-39 b', FitConfig(mission='jwst', **kw))
    curves = CurveSet(2455000, 4, 100, 0.25, 12)
    curves.curves = [(f'c{f}_{i}.csv', f) for f, n in enumerate(counts) for i in range(n)]
    return run, curves


def test_folded_is_replaced_when_no_filter_can_measure_the_period(capsys):
    run, curves = run_with([1, 1])                     # two visits, one filter each
    run.choose_fitting_mode(curves)
    assert run.fitting_mode() == 'all'
    out = ' '.join(capsys.readouterr().out.split())    # rich wraps lines
    assert "fitting_mode='all'" in out and 'All 2 lightcurves will be fitted together' in out
    assert run.config.fitting_mode == 'folded'         # the user's setting is untouched


@pytest.mark.parametrize('counts', [[3, 1], [14, 1], [2, 4, 1], [1], [2]])
def test_folded_stays_with_one_filter_or_a_filter_of_three_curves(counts, capsys):
    run, curves = run_with(counts)
    run.choose_fitting_mode(curves)
    assert run.fitting_mode() == 'folded' and capsys.readouterr().out == ''


@pytest.mark.parametrize('mode', ['all', 'batched', 'auto'])
def test_a_mode_other_than_folded_is_not_overridden(mode, capsys):
    run, curves = run_with([1, 1], fitting_mode=mode)
    run.choose_fitting_mode(curves)
    assert run.fitting_mode() == mode and capsys.readouterr().out == ''


def test_the_mode_is_passed_to_transitfit(monkeypatch):
    seen = {}
    monkeypatch.setattr(retrieval, 'run_retrieval', lambda *a, **k: seen.update(k))
    run, curves = run_with([1, 1])
    run.config.resolve()
    run.host_T = run.host_z = run.host_r = run.host_logg = (1, 0.1)
    run.choose_fitting_mode(curves)
    run.fit('filters.csv')
    assert seen['fitting_mode'] == 'all'


def test_before_a_choice_the_runs_own_setting_is_used():
    run, _ = run_with([1, 1])
    assert run.fitting_mode() == 'folded'


# --- the alignment check after a folded fit ----------------------------------

import pandas as pd

from firefly.analysis.alignment import fold_alignment, misaligned

DAY = 86400.0


def results_folder(tmp_path, folded, filters):
    """TransitFit's output folder: the folded fit, and each filter's own fit.
    `folded` is (P, t0); `filters` a list of (t0 gap s, t0 error s, P gap sigma, P error)."""
    folder = tmp_path / 'output_parameters'
    folder.mkdir()
    pd.DataFrame({'Parameter': ['P', 't0'], 'Best': folded, 'Error': [1e-6, 1e-4]}
                 ).to_csv(folder / 'Complete_results.csv', index=False)
    for i, (gap, err, p_sigma, p_err) in enumerate(filters):
        sub = folder / f'filter_{i}_parameters'
        sub.mkdir()
        pd.DataFrame({'Parameter': ['P', 't0'],
                      'Best': [folded[0] + p_sigma * p_err, folded[1] + gap / DAY],
                      'Error': [p_err, err / DAY]}
                     ).to_csv(sub / f'filter_{i}_summary.csv', index=False)
    return str(folder)


def test_the_known_bad_run_is_flagged_in_seconds_and_sigma(tmp_path):
    # measured on NIRISS + G235H, folded with the archive priors (ADR 0010)
    folder = results_folder(tmp_path, (4.0552933, 2460497.23089),
                            [(226.1, 46.5, 1.1, 3.1e-6), (-166.0, 39.8, -0.9, 2.6e-6)])
    table = fold_alignment(folder)
    assert table.t0_gap_s.round(1).tolist() == [226.1, -166.0]
    warnings = misaligned(table, ['NIRISS', 'G235H'])
    assert len(warnings) == 2 and 'NIRISS' in warnings[0] and '+226 s' in warnings[0]
    assert '+4.9 sigma' in warnings[0]


def test_a_run_whose_filters_agree_is_silent(tmp_path):
    # measured on HAT-P-26 b: every filter within 1.7 sigma
    gaps = [(-33.4, 128.5, -0.1, 1e-5), (-28.6, 76.7, 1.2, 1e-5), (-203.5, 124.9, -1.7, 1e-5),
            (250.1, 318.1, 1.2, 1e-5), (37.9, 80.9, 1.0, 1e-5), (47.5, 63.8, -1.9, 1e-5)]
    table = fold_alignment(results_folder(tmp_path, (4.2344976, 2458319.61799), gaps))
    assert len(table) == 6 and misaligned(table, list('abcdef')) == []


def test_a_large_period_gap_alone_is_reported(tmp_path):
    table = fold_alignment(results_folder(tmp_path, (4.0552804, 2460314.74285),
                                          [(-14.0, 11.9, -0.9, 1e-6), (10.0, 80.0, 3.1, 1e-6)]))
    warnings = misaligned(table, ['TESS', 'NIRISS'])
    assert len(warnings) == 1 and 'NIRISS' in warnings[0] and 'the period by +3.1 sigma' in warnings[0]


def test_missing_or_odd_files_mean_no_check_not_an_error(tmp_path):
    assert fold_alignment(str(tmp_path / 'nowhere')) is None
    empty = tmp_path / 'empty'
    empty.mkdir()
    assert fold_alignment(str(empty)) is None
    pd.DataFrame({'Parameter': ['a'], 'Best': [1]}).to_csv(empty / 'Complete_results.csv', index=False)
    assert fold_alignment(str(empty)) is None


def test_a_fixed_period_still_gets_the_t0_check(tmp_path):
    folder = results_folder(tmp_path, (4.0552933, 2460497.23089),
                            [(300.0, 40.0, 0.0, 1e-6), (-5.0, 40.0, 0.0, 1e-6)])
    for i in (0, 1):                                     # P fixed: its error is '-'
        path = tmp_path / 'output_parameters' / f'filter_{i}_parameters' / f'filter_{i}_summary.csv'
        d = pd.read_csv(path, dtype=str)
        d.loc[d.Parameter == 'P', 'Error'] = '-'
        d.to_csv(path, index=False)
    table = fold_alignment(folder)
    assert table.P_sigma.isna().all() and table.t0_sigma.round(1).tolist() == [7.5, -0.1]
    warnings = misaligned(table, ['a', 'b'])
    assert len(warnings) == 1 and '(the period is fixed)' in warnings[0] and "'a'" in warnings[0]


def test_a_zero_error_does_not_lose_the_table(tmp_path):
    folder = results_folder(tmp_path, (4.0, 2460000.0), [(30.0, 0.0, 0.0, 1e-6)])
    table = fold_alignment(folder)
    assert table.t0_sigma.isna().all() and len(table) == 1


def test_filters_are_listed_in_numerical_order(tmp_path):
    folder = results_folder(tmp_path, (4.0, 2460000.0), [(1.0, 10.0, 0.0, 1e-6)] * 12)
    assert fold_alignment(folder)['filter'].tolist() == list(range(12))


def checked(tmp_path, monkeypatch, filters, mode='folded', labels=('TESS', 'NIRISS')):
    monkeypatch.chdir(tmp_path)
    run = MultiRetrieval('WASP-39 b', FitConfig(mission='jwst', fitting_mode=mode))
    run.results_folder = results_folder(tmp_path, (4.0552933, 2460497.23089), filters)
    run.exo_folder = str(tmp_path / 'run')
    run._fitting_mode = mode
    run.check_fold(list(labels), 20)
    return run


def test_a_misaligned_fold_is_warned_about_and_recorded(tmp_path, monkeypatch, capsys):
    run = checked(tmp_path, monkeypatch, [(226.1, 46.5, 1.1, 3e-6), (-5.0, 40.0, 0.0, 3e-6)])
    out = ' '.join(capsys.readouterr().out.split())
    assert "Warning: Filter 'TESS'" in out and "fit all 20 lightcurves together with fitting_mode='all'" in out
    saved = pd.read_csv(tmp_path / 'run' / 'fold_alignment.csv')
    assert saved['label'].tolist() == ['TESS', 'NIRISS'] and len(saved) == 2


def test_an_aligned_fold_is_recorded_without_a_warning(tmp_path, monkeypatch, capsys):
    checked(tmp_path, monkeypatch, [(5.0, 40.0, 0.1, 3e-6), (-5.0, 40.0, 0.0, 3e-6)])
    assert capsys.readouterr().out == ''
    assert (tmp_path / 'run' / 'fold_alignment.csv').exists()


def test_no_check_for_one_filter_or_another_mode(tmp_path, monkeypatch, capsys):
    for name, kwargs in [('one', dict(filters=[(900.0, 40.0, 0.0, 3e-6)], labels=('TESS',))),
                         ('other', dict(filters=[(900.0, 40.0, 0.0, 3e-6)] * 2, mode='all'))]:
        (tmp_path / name).mkdir()
        checked(tmp_path / name, monkeypatch, **kwargs)
        assert not (tmp_path / name / 'run').exists()
    assert capsys.readouterr().out == ''


def test_missing_per_filter_files_give_one_line_and_no_error(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    run = MultiRetrieval('WASP-39 b', FitConfig(mission='jwst'))
    run.results_folder = str(tmp_path / 'nothing')
    run.exo_folder = str(tmp_path / 'run')
    run.check_fold(['a', 'b'], 5)
    assert 'Unable to compare' in capsys.readouterr().out


def test_a_duplicated_row_in_a_results_file_cannot_stop_the_run(tmp_path, monkeypatch, capsys):
    run = checked(tmp_path, monkeypatch, [(226.1, 46.5, 1.1, 3e-6), (-5.0, 40.0, 0.0, 3e-6)])
    capsys.readouterr()
    path = tmp_path / 'output_parameters' / 'Complete_results.csv'
    d = pd.read_csv(path)
    pd.concat([d, d[d.Parameter == 't0']]).to_csv(path, index=False)      # two t0 rows
    run.check_fold(['TESS', 'NIRISS'], 20)                                  # must not raise
    assert 'Unable to compare' in capsys.readouterr().out


def test_the_mode_used_is_recorded_in_the_run_folder(tmp_path, monkeypatch):
    import json
    monkeypatch.chdir(tmp_path)
    run, curves = run_with([1, 1])
    run.exo_folder = str(tmp_path / 'run')
    run.choose_fitting_mode(curves)
    run.write_fitting_mode()
    assert json.loads((tmp_path / 'run' / 'fitting_mode.json').read_text()) == \
        {'requested': 'folded', 'used': 'all'}
