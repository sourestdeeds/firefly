"""The cheap validation scripts keep working on the fixtures (their results are regression checks)."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'timing_audit.py'


@pytest.fixture(scope='module')
def audit():
    spec = importlib.util.spec_from_file_location('timing_audit', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_timing_audit_reproduces_the_numbers_recorded_on_2026_12_07(audit):
    planets = audit.instruments()
    archive, groups = planets['WASP-39 b']
    times = audit.time_curves(archive, groups)
    assert int(times.time.notna().sum()) == 9 and len(times) == 10
    result = audit.leave_one_instrument_out(times).dropna(subset=['offset_s'])
    by = result.groupby('instrument').apply(
        lambda g: np.average(g.offset_s, weights=1 / g.sigma_s ** 2), include_groups=False)
    # measured -59 s (TESS), +52 s (NIRISS), +101 s (G235H): a regression check, not a result about JWST
    assert -90 < by['TESS'] < -30 and 20 < by['NIRISS'] < 85 and 60 < by['NIRSpec G235H'] < 140
    # the weighted offsets of a curve and of its instrument use the line's error at that epoch
    assert (result.sigma_s > result.own_error_s).all()


def test_the_other_planet_has_the_opposite_sign_for_niriss(audit):
    archive, groups = audit.instruments()['HAT-P-26 b']
    result = audit.leave_one_instrument_out(audit.time_curves(archive, groups)).dropna(subset=['offset_s'])
    niriss = result[result.instrument == 'NIRISS'].iloc[0]
    assert niriss.offset_s < 0 < result[result.instrument == 'TESS'].offset_s.mean()
