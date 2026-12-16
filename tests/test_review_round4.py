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
