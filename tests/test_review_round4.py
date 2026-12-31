"""
Fixes from the fourth code review pass (0.30.1): the O-C panel's limits must hold the data.
"""
import numpy as np
import pytest

from firefly.plotting.timing import oc_limits


@pytest.mark.parametrize('values', [
    [-3., 1., 2.],               # mixed signs: the original rule
    [4., 5., 6.],                # all positive, a constant offset from the reference
    [-6., -5., -4.],             # all negative
    [5., 5., 5.],                # no spread
    [0., 0.],
    [np.nan, 4., 6.],
])
def test_oc_limits_hold_every_value(values):
    low, high = oc_limits(values)
    assert low < np.nanmin(values) or low == np.nanmin(values) == 0
    assert high > np.nanmax(values) or high == np.nanmax(values) == 0
    assert low < high or values == [0., 0.]


def test_oc_limits_keep_the_original_rule_for_mixed_signs():
    assert oc_limits([-2., 3.]) == (-3., 6.)


# ---- the O-C plots and the other review findings (0.30.2) ----

import matplotlib
import pandas as pd

from firefly import oc, oc_fold
from firefly.missions import cheops
from firefly.results import append_summary

matplotlib.use('Agg')


@pytest.fixture
def figures(monkeypatch):
    """Every figure that savefig is called on, as it was drawn."""
    from matplotlib.figure import Figure
    saved, real = [], Figure.savefig

    def keep(self, *a, **k):
        saved.append(self)
        return real(self, *a, **k)
    monkeypatch.setattr(Figure, 'savefig', keep)
    return saved


def _ttv_files(folder, offsets, errors, spacing=6.0, t0=2458000.0):
    """A TTV results file and the epoch files for oc_fold: one fitted t0 per epoch, as TransitFit writes them."""
    import os
    n = len(offsets)
    os.makedirs(f'{folder}/firefly_runs/X b', exist_ok=True)
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': np.arange(n),
                  'Best': t0 + np.asarray(offsets), 'Error': errors}
                 ).to_csv(f'{folder}/firefly_runs/X b/r.csv', index=False)
    for i in range(n):
        pd.DataFrame({'Time': [t0 + spacing * i]}).to_csv(f'{folder}/firefly_runs/X b/{i}.csv')
    pd.DataFrame({'Path': [f'firefly_runs/X b/{i}.csv' for i in range(n)], 'Epochs': np.arange(n)}
                 ).to_csv(f'{folder}/firefly_runs/X b/data_paths.csv', index=False)


def _points(ax):
    """The data points (scatter offsets) of a panel."""
    return max((c.get_offsets() for c in ax.collections if len(c.get_offsets())), key=len)


def test_oc_fold_a_late_transit_is_a_positive_o_c(tmp_path, monkeypatch, figures):
    """O-C is observed (fitted) minus calculated (reference), as in oc(): a transit 2 minutes late plots above zero."""
    monkeypatch.chdir(tmp_path)
    _ttv_files(tmp_path, np.full(10, 2 / 1440), np.full(10, 1e-4))
    oc_fold(2458000.0, 1e-4, 3.0, file='firefly_runs/X b/r.csv', exoplanet='X b')
    y = _points(figures[-1].axes[0])[:, 1]
    assert y.mean() == pytest.approx(2.0, abs=1e-6)
    low, high = figures[-1].axes[0].get_ylim()
    assert low < y.min() and y.max() < high           # all-positive values were cut off by the old limits


def test_oc_fold_periodogram_is_drawn_in_days_and_peaks_at_the_returned_period(tmp_path, monkeypatch, figures):
    """A 30 day signal sampled every 6 days: the returned period, the line's peak and the label all say about 30 d."""
    monkeypatch.chdir(tmp_path)
    n = 30
    offsets = 0.004 * np.sin(2 * np.pi * (6.0 * np.arange(n)) / 30.0)
    _ttv_files(tmp_path, offsets, np.full(n, 1e-4))
    *_, best_P = oc_fold(2458000.0, 1e-4, 3.0, file='firefly_runs/X b/r.csv', exoplanet='X b')
    assert best_P == pytest.approx(30.0, rel=0.05)
    ls_ax = figures[-1].axes[2]
    line = ls_ax.get_lines()[0]
    x, y = line.get_xdata(), line.get_ydata()
    assert x[np.argmax(y)] == pytest.approx(best_P)        # P x best_P (90 d) before
    label = [t.get_text() for t in ls_ax.texts if t.get_text().startswith('Peak')][0]
    assert f'{best_P:.2f}' in label


def test_oc_and_oc_fold_close_their_figures(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    monkeypatch.chdir(tmp_path)
    _ttv_files(tmp_path, 0.001 * np.sin(np.arange(12)), np.full(12, 2e-4))
    before = len(plt.get_fignums())
    oc_fold(2458000.0, 1e-4, 3.0, file='firefly_runs/X b/r.csv', exoplanet='X b')
    oc(2458000.0, 1e-3, file='firefly_runs/X b/r.csv', exoplanet='X b')
    assert len(plt.get_fignums()) == before


def test_oc_combines_the_two_errors_in_quadrature(tmp_path, monkeypatch, figures):
    """Fitted error 2e-4 d and reference error 1e-3 d: the old code subtracted them and got a negative error."""
    monkeypatch.chdir(tmp_path)
    _ttv_files(tmp_path, 0.001 * np.sin(np.arange(12)), np.full(12, 2e-4))
    oc(2458000.0, 1e-3, file='firefly_runs/X b/r.csv', exoplanet='X b')
    ax = figures[-1].axes[0]
    bars = [c for c in ax.collections if c.__class__.__name__ == 'LineCollection'][0]
    half = np.abs(np.diff([seg[:, 1] for seg in bars.get_segments()], axis=1)).ravel() / 2
    assert half == pytest.approx(np.hypot(2e-4, 1e-3) * 1440)


def test_newest_versions_does_not_count_a_missing_value_as_yes():
    table = pd.DataFrame({'file_key': ['CH_PR1_TG1_V0200', 'CH_PR1_TG2_V0200', 'CH_PR1_TG3_V0200'],
                          'status_published': [True, np.nan, None], 'db_lc_available': [True, True, True]})
    assert cheops.newest_versions(table)['file_key'].tolist() == ['CH_PR1_TG1_V0200']
    table = pd.DataFrame({'file_key': ['CH_PR1_TG1_V0200', 'CH_PR1_TG2_V0200'],
                          'status_published': [True, True], 'db_lc_available': [np.nan, 1.0]})
    assert cheops.newest_versions(table)['file_key'].tolist() == ['CH_PR1_TG2_V0200']


def test_a_planet_run_again_keeps_both_rows_in_run_order(tmp_path):
    """Many rows, because a short sort is stable whatever its kind."""
    path = tmp_path / 'spear.csv'
    for k in range(60):
        append_summary(str(path), {'pl_name': 'B b' if k % 2 else 'A b', 'a_rs': k})
    t = pd.read_csv(path)
    assert t['pl_name'].tolist() == ['A b'] * 30 + ['B b'] * 30
    assert t['a_rs'].tolist() == list(range(0, 60, 2)) + list(range(1, 60, 2))


def test_mast_prints_its_table_without_wrapping_it(capsys, monkeypatch):
    """The table was printed with rich's print, which wrapped every row at 80 columns when not on a terminal (the long HLSP names of a real planet)."""
    import types
    from astropy.table import Table
    from firefly import discovery
    names = ['hlsp_cdips_tess_ffi_gaiatwo0003767805209112436736-s0035-cam1-ccd2_tess_v01_llc',
             'tess2019058134432-s0009-0000000036734222-0139-s']
    table = Table({'obs_id': names, 'target_name': ['36734222'] * 2, 't_exptime': [1800., 120.],
                   'provenance_name': ['CDIPS', 'SPOC'], 'project': ['TESS'] * 2})
    fake = types.SimpleNamespace(load=lambda: None, search=lambda q: (('WASP-43 b', 100), [('WASP-43 b', 100)]),
                                 tic=lambda p: 'TIC 36734222')
    monkeypatch.setattr(discovery.archives, 'catalog', fake)
    monkeypatch.setattr(discovery.obs, 'query_criteria', lambda **k: table)
    discovery.mast('wasp43b')
    rows = [l for l in capsys.readouterr().out.splitlines() if l.startswith(('+', '|'))]
    assert len(rows) == 6 and len({len(r) for r in rows}) == 1 and len(rows[0]) > 80
    assert all(r[0] == r[-1] for r in rows)
