"""The per-epoch window is capped for short periods (ADR 0037): the unit rule, and real WASP-18 b data."""
import os
import shutil

import numpy as np
import pandas as pd
import pytest

from firefly.config import FitConfig
from firefly.curves import CurveSet, capped_window

FIXTURE = os.path.join(os.path.dirname(__file__), 'fixtures', 'wasp18b_tess', 's0002_first5d_every4th.csv')
P, T0 = 0.9414523676521477, 2460009.5311835967             # WASP-18 b, as the baseline run fitted it
T14 = 132.0                                                  # minutes (the archive's 2.2 h)


def test_a_window_that_reaches_past_the_cap_is_cut_back():
    # +-0.15 of 22.6 h is 3.39 h each side: 203 minutes against the 198 of 1.5 transit durations
    w = capped_window(12, P, T14)
    assert 0.5 * T14 * w == pytest.approx(0.15 * P * 1440)
    assert w == pytest.approx(3.081, abs=1e-3)                  # 2 x 203.3 / 132; the old 12 is six transit durations, 0.58 of the orbit each side


def test_a_long_period_keeps_the_window_it_was_given():
    assert capped_window(12, 22.343, 400.0) == 12            # KOI-94 d: 6 T14 is 0.075 of the orbit
    assert capped_window(3.0, 0.94, 132.0) == 3.0           # a window already narrower than the cap
    assert capped_window(12, 4.055, 168.0) == pytest.approx(2 * 0.15 * 4.055 * 1440 / 168)      # WASP-39 b: 0.157 -> 0.15


def test_a_long_transit_keeps_a_baseline_of_1_5_durations_each_side():
    # P = 0.5 d, T14 = 100 min: 0.15 P is 108 minutes, less than 1.5 T14 = 150
    w = capped_window(12, 0.5, 100.0)
    assert 0.5 * 100.0 * w == pytest.approx(150.0)


@pytest.mark.parametrize('window, P_, t14', [(None, P, T14), (12, P, 0), (12, P, None), (12, P, float('nan')), (12, None, T14)])
def test_what_cannot_be_capped_is_left_alone(window, P_, t14):
    assert capped_window(window, P_, t14) == window


def test_no_cap_when_asked_for_none():
    assert capped_window(12, P, T14, phase=None) == 12
    assert CurveSet(T0, P, T14, 0.25, 12).window == 12                     # the default of CurveSet itself: as given


def test_firefly_caps_by_default_and_the_argument_is_in_the_config():
    assert FitConfig().window_phase == 0.15


def test_real_wasp18b_curves_cover_the_whole_orbit_without_the_cap_and_a_third_of_it_with(tmp_path):
    """Sector 2 of WASP-18 b (first 5 days, every 4th point): the old window gave the secondary eclipse at both ends of every curve."""
    t = pd.read_csv(FIXTURE).Time.values
    t0 = T0 - P * np.round((T0 - t.mean()) / P)                          # a transit inside the slice
    spans = {}
    for phase in (None, 0.15):
        folder = tmp_path / str(phase)
        folder.mkdir()
        csv = folder / 'sector.csv'
        shutil.copy(FIXTURE, csv)
        curves = CurveSet(t0, P, T14, 0.25, 12, window_phase=phase)
        curves.split(str(csv), 0)
        assert len(curves) >= 4
        spans[phase] = []
        for path in curves.paths:
            ph = ((pd.read_csv(path).Time.values - t0) / P + 0.5) % 1 - 0.5
            spans[phase].append((ph.min(), ph.max()))
    old, new = np.array(spans[None]), np.array(spans[0.15])
    assert len(old) == len(new)                                          # no epoch lost to the cap
    assert np.median(old[:, 1] - old[:, 0]) > 0.9                        # the whole orbit
    assert (new[:, 0] >= -0.151).all() and (new[:, 1] <= 0.151).all()    # +-0.15 of the orbit
    half_transit = 0.5 * T14 / 1440 / P
    assert (new[:, 0] < -half_transit - 0.04).all() and (new[:, 1] > half_transit + 0.04).all()      # a baseline each side of the transit


def test_the_note_says_what_was_done_and_is_empty_when_nothing_was():
    note = CurveSet(T0, P, T14, 0.25, 12, window_phase=0.15).window_note()
    assert '3.4 h' in note and '0.15 of the orbit' in note and '13.2 h' in note
    assert CurveSet(T0, 22.343, 400.0, 0.25, 12, window_phase=0.15).window_note() == ''


def test_the_run_passes_its_setting_to_the_curves_and_says_so(capsys):
    """Retrieval.curve_set uses the config's window_phase and prints the note once."""
    import types
    from firefly.retrieval import Retrieval
    run = types.SimpleNamespace(t0=T0, P=P, t14=T14, config=FitConfig())
    curves = Retrieval.curve_set(run)
    assert curves.window == pytest.approx(3.081, abs=1e-3)
    assert capsys.readouterr().out.count('Window: +-3.4 h') == 1
    run.config = FitConfig(window_phase=None)
    assert Retrieval.curve_set(run).window == 12 and capsys.readouterr().out == ''
