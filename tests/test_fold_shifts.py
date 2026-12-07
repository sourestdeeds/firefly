"""
The folded-curve shifts of check_fold (ADR 0015): each filter's folded curve slid in time along the
folded model. Real files: the folded fit of the all-missions HAT-P-26 b run that did not converge
(ADR 0014) and the joint TESS + NIRISS fit of WASP-39 b.
"""
import shutil
from pathlib import Path

import pandas as pd
import pytest

from firefly.alignment import MIN_SHIFT_S, folded_shifts, late_filters

RUNS = Path(__file__).parent / 'fixtures' / 'folded_runs'
LABELS_26 = ['TESS', 'JWST NIRISS/SOSS', 'External I', 'External R', 'External g', 'External i',
             'External r', 'External z', 'External (1100-1650 nm)']


@pytest.fixture(scope='module')
def failed_run():
    return folded_shifts(str(RUNS / 'hatp26b_all_missions'))


def test_the_failed_run_has_three_filters_out_of_time_with_the_folded_model(failed_run):
    s = failed_run.set_index('filter')
    # measured: NIRISS -196 +- 32 s, HST -323 +- 17 s, g +436 +- 105 s (against the folded model
    # of that run, whose geometry was wrong)
    assert -230 < s.loc[1, 'shift_s'] < -160 and 20 < s.loc[1, 'shift_err_s'] < 45
    assert -350 < s.loc[8, 'shift_s'] < -290 and 10 < s.loc[8, 'shift_err_s'] < 25
    assert 380 < s.loc[4, 'shift_s'] < 490
    warnings = late_filters(failed_run, LABELS_26)
    assert len(warnings) == 3
    assert any("'JWST NIRISS/SOSS'" in w and 'sigma' in w for w in warnings)
    assert any("'External (1100-1650 nm)'" in w for w in warnings)


def test_a_filter_timed_to_a_few_seconds_is_not_flagged_for_a_small_offset():
    s = folded_shifts(str(RUNS / 'wasp39b_tess_niriss'))
    niriss = s.set_index('filter').loc[1]
    assert niriss.shift_sigma > 5 and abs(niriss.shift_s) < MIN_SHIFT_S     # 17 +- 2 s
    assert late_filters(s, ['TESS', 'JWST NIRISS/SOSS']) == []


def test_a_missing_file_or_a_law_that_is_not_quadratic_gives_none(tmp_path):
    assert folded_shifts(str(tmp_path)) is None
    shutil.copytree(RUNS / 'wasp39b_tess_niriss', tmp_path / 'run')
    summary = tmp_path / 'run' / 'output_parameters' / 'summary_output.csv'
    table = pd.read_csv(summary)
    table[table.Parameter != 'u1'].to_csv(summary, index=False)
    assert folded_shifts(str(tmp_path / 'run')) is None


def test_check_fold_reports_the_late_filters_and_writes_the_shifts(tmp_path, monkeypatch, capsys):
    from firefly.config import FitConfig
    from firefly.retrieval import MultiRetrieval
    import firefly.retrieval as retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'hatp26b_all_missions', tmp_path / 'firefly' / 'HAT-P-26 b')
    run = MultiRetrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst', 'external']))
    run._fitting_mode = 'folded'
    # the per-filter comparison of ADR 0010 passes everything, as it did on the real run
    table = pd.DataFrame(dict(filter=range(9), t0_gap_s=0., t0_err_s=100., t0_sigma=0.5,
                              P_sigma=0.5))
    monkeypatch.setattr(retrieval, 'fold_alignment', lambda folder: table.copy())
    run.check_fold(LABELS_26, 19)
    out = ' '.join(capsys.readouterr().out.split())
    assert out.count('Warning:') == 3 and "its folded curve is" in out
    assert "fitting_mode='all'" in out
    written = pd.read_csv(tmp_path / 'firefly' / 'HAT-P-26 b' / 'fold_alignment.csv')
    assert {'shift_s', 'shift_err_s', 'shift_sigma'} <= set(written.columns) and len(written) == 9
    assert written.loc[written['filter'] == 8, 'shift_sigma'].iloc[0] < -10


def test_check_fold_still_reports_when_the_per_filter_results_are_missing(tmp_path, monkeypatch, capsys):
    from firefly.config import FitConfig
    from firefly.retrieval import MultiRetrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'hatp26b_all_missions', tmp_path / 'firefly' / 'HAT-P-26 b')
    run = MultiRetrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst', 'external']))
    run._fitting_mode = 'folded'
    run.check_fold(LABELS_26, 19)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'wrote no per-filter results' in out and out.count('Warning:') == 3
