"""The comparison of two scoreboard folders (validation/scoreboard/compare.py): the arithmetic, on the baseline's real KELT-11 b and WASP-43 b values."""
import importlib.util
import math
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'scoreboard' / 'compare.py'


@pytest.fixture(scope='module')
def cmp():
    spec = importlib.util.spec_from_file_location('scoreboard_compare', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_a_fit_that_moves_towards_the_target_is_not_flagged(cmp):
    # KELT-11 b inclination in the 2026-12-13 baseline: 65.1557 +- 9.0 against the consensus 85.3 +- 0.43; a tighter fit nearer it
    c = cmp.compare((65.1557, 9.0), (84.0, 2.0), (85.3, 0.43))
    assert c['d_old'] == pytest.approx(2.24, abs=0.02) and c['d_new'] == pytest.approx(0.63, abs=0.02)
    assert c['moved'] == pytest.approx((1.3 - 20.1443) / math.hypot(2.0, 0.43), rel=1e-4)       # the new error sets the unit
    assert c['moved'] < 0 and not c['worse'] and c['error_ratio'] == pytest.approx(2.0 / 9.0)


def test_a_fit_that_moves_away_by_more_than_a_sigma_is_flagged(cmp):
    # WASP-43 b a/R* in the baseline: 4.82589 +- 0.022 against the paper's 4.951 +- 0.034, moved a further 0.1 away
    c = cmp.compare((4.82589, 0.022), (4.72589, 0.022), (4.951, 0.034))
    assert c['worse'] and c['moved'] == pytest.approx(0.1 / math.hypot(0.022, 0.034), rel=1e-6)
    assert not cmp.compare((4.82589, 0.022), (4.80, 0.022), (4.951, 0.034))['worse']


def test_without_a_target_nothing_is_flagged(cmp):
    c = cmp.compare((1.0, 0.1), (2.0, 0.1), None)
    assert math.isnan(c['d_old']) and math.isnan(c['moved']) and not c['worse']


def test_a_fit_with_no_transit_is_named_whatever_its_sigma(cmp):
    # the 2026-12-13 baselines: 55 Cnc e a/R* 3.67, i 70.0, k 0.023 (b 1.26); KELT-11 b 6.27, 65.2, 0.047 (b 2.63); the consensus 55 Cnc e 3.52, 84.65 (b 0.33)
    assert cmp.validity(3.6709, 70.0059, 0.0231) == 'NO TRANSIT'
    assert cmp.validity(6.27065, 65.1557, 0.0468) == 'NO TRANSIT'
    assert cmp.validity(5.37685, 78.3253, 0.0142) == 'NO TRANSIT'       # the 3 degree prior: b 1.09 against 1 + k 1.014
    assert cmp.validity(3.52, 84.65, 0.0187) == ''
    assert cmp.validity(5.87, 81.7, 0.165) == 'grazing'                 # TrES-3 b: b 0.84 against 1 - k 0.835, and the consensus is as grazing
    assert cmp.impact_parameter(3.52, 84.65) == pytest.approx(0.33, abs=0.005)
