"""
The folded-curve shifts of check_fold (ADR 0015): each filter's folded curve slid in time along the
folded model. Real files: the folded fit of the all-missions HAT-P-26 b run that did not converge
(ADR 0014) and the joint TESS + NIRISS fit of WASP-39 b.
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.analysis.alignment import MIN_SHIFT_S, folded_shifts, late_filters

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
    from firefly.retrieval import Retrieval
    import firefly.retrieval as retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'hatp26b_all_missions', tmp_path / 'firefly_runs' / 'HAT-P-26 b')
    run = Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst', 'external']))
    run._fitting_mode = 'folded'
    # the per-filter comparison of ADR 0010 passes everything, as it did on the real run
    table = pd.DataFrame(dict(filter=range(9), t0_gap_s=0., t0_err_s=100., t0_sigma=0.5,
                              P_sigma=0.5))
    monkeypatch.setattr(retrieval.checks, 'fold_alignment', lambda folder: table.copy())
    run.check_fold(LABELS_26, 19)
    out = ' '.join(capsys.readouterr().out.split())
    assert out.count("its folded curve is") == 3         # the three late filters (the batches add three more)
    assert "fitting_mode='all'" in out
    written = pd.read_csv(tmp_path / 'firefly_runs' / 'HAT-P-26 b' / 'fold_alignment.csv')
    assert {'shift_s', 'shift_err_s', 'shift_sigma'} <= set(written.columns) and len(written) == 9
    assert written.loc[written['filter'] == 8, 'shift_sigma'].iloc[0] < -10


def test_check_fold_still_reports_when_the_per_filter_results_are_missing(tmp_path, monkeypatch, capsys):
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'hatp26b_all_missions', tmp_path / 'firefly_runs' / 'HAT-P-26 b')
    run = Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst', 'external']))
    run._fitting_mode = 'folded'
    run.check_fold(LABELS_26, 19)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'did not save separate results for each filter' in out and out.count("its folded curve is") == 3


# ---- the folded batches (roadmap action 2, F9 of the review) --------------------------------

from firefly.analysis.alignment import batch_gaps, batches_disagree, folded_batches


def batch(a, a_lo, a_hi, inc, inc_lo, inc_hi, ecc=0., w=90.):
    return pd.DataFrame(dict(Parameter=['a', 'inc', 'ecc', 'w', 'rp'],
                             Best=[a, inc, ecc, w, 0.1],
                             Lower_error=[a_lo, inc_lo, float('nan'), float('nan'), -0.001],
                             Upper_error=[a_hi, inc_hi, float('nan'), float('nan'), 0.001]))


def test_the_two_batches_of_the_failed_run_disagree_about_the_geometry():
    batches = folded_batches(str(RUNS / 'hatp26b_all_missions'))
    assert len(batches) == 2
    gaps = batch_gaps(batches).set_index('parameter')
    # measured: a/R* 7.06 against 11.14 (8.7 sigma), i 80.9 against 87.1, eccentricity 0.45 against 0.11
    assert gaps.loc['a', 'flagged'] and 8 < gaps.loc['a', 'gap_sigma'] < 9.5
    assert gaps.loc['inc', 'flagged'] and gaps.loc['ecc', 'flagged']
    assert not gaps.loc['w', 'flagged']                       # omega is poorly constrained: 1.6 sigma
    warnings = batches_disagree(batch_gaps(batches))
    assert len(warnings) == 3 and any("'ecc'" in w and '0.4516' in w for w in warnings)


def test_batches_that_agree_are_not_flagged_and_the_edge_is_at_three_sigma():
    # facing errors 0.3 and 0.4 combine to 0.5: a gap of 1.4 is 2.8 sigma, 1.6 is 3.2 sigma
    for gap, flagged in ((1.4, False), (1.6, True)):
        gaps = batch_gaps([batch(11.0, -0.3, 0.3, 87., -0.3, 0.3), batch(11.0 + gap, -0.4, 0.4, 87., -0.3, 0.3)])
        assert bool(gaps.set_index('parameter').loc['a', 'flagged']) is flagged
    # fixed parameters (no errors) are skipped, not flagged
    assert set(gaps.parameter) == {'a', 'inc'}


def test_the_errors_used_face_each_other():
    # the lower batch has a long upper tail and the upper one a short lower tail: the facing errors
    # are 2.0 and 0.1, not the long tail of the upper one
    gaps = batch_gaps([batch(7.0, -0.1, 2.0, 87., -.3, .3), batch(11.0, -0.1, 3.0, 87., -.3, .3)])
    assert abs(gaps.set_index('parameter').loc['a', 'gap_sigma'] - 4.0 / np.hypot(2.0, 0.1)) < 1e-9


def test_a_single_batch_or_none_gives_nothing():
    assert batch_gaps([batch(11, -.3, .3, 87, -.3, .3)]).empty
    assert folded_batches(str(RUNS / 'wasp39b_tess_niriss')).__len__() == 1


def test_check_fold_flags_the_disagreeing_batches_and_writes_them(tmp_path, monkeypatch, capsys):
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'hatp26b_all_missions', tmp_path / 'firefly_runs' / 'HAT-P-26 b')
    run = Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst', 'external']))
    run._fitting_mode = 'folded'
    run.check_fold(LABELS_26, 19)
    out = ' '.join(capsys.readouterr().out.split())
    assert "The folded batches 0 and 1 disagree about 'a'" in out and 'a single batch' in out
    table = pd.read_csv(tmp_path / 'firefly_runs' / 'HAT-P-26 b' / 'batch_consistency.csv')
    assert table.flagged.sum() == 3 and len(table) == 4


def test_a_run_without_batch_files_is_not_disturbed(tmp_path, monkeypatch, capsys):
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'wasp39b_tess_niriss', tmp_path / 'firefly_runs' / 'WASP-39 b')
    run = Retrieval('WASP-39 b', FitConfig(mission=['tess', 'jwst']))
    run._fitting_mode = 'folded'
    run.check_fold(['TESS', 'JWST NIRISS/SOSS'], 9)
    assert 'disagree' not in capsys.readouterr().out
    assert not (tmp_path / 'firefly_runs' / 'WASP-39 b' / 'batch_consistency.csv').exists()


def test_without_plots_there_are_no_batch_tables_and_it_says_so(tmp_path, monkeypatch, capsys):
    """TransitFit writes the batch tables only when plotting; the check must not be silent about that."""
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    shutil.copytree(RUNS / 'wasp39b_tess_niriss', tmp_path / 'firefly_runs' / 'WASP-39 b')
    shutil.rmtree(tmp_path / 'firefly_runs' / 'WASP-39 b' / 'plots')
    for plot, said in ((False, True), (True, False)):
        run = Retrieval('WASP-39 b', FitConfig(mission=['tess', 'jwst'], plot=plot))
        run._fitting_mode = 'folded'
        run.check_fold(['TESS', 'JWST NIRISS/SOSS'], 9)
        out = ' '.join(capsys.readouterr().out.split())
        assert ('were not compared with each other' in out) is said
