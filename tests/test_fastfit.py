"""ADR 0045 (firefly/analysis/fast_fit.py): the fast fit of the folded curve, its trust rules and the per-curve closed form, on synthetic transits."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(ROOT, 'validation', 'fastfit'))
sys.path.insert(0, os.path.join(ROOT, 'validation', 'marginal'))
pytest.importorskip('batman')
from firefly.analysis import fast_fit as ff  # noqa: E402
import marginal as mg  # noqa: E402

P, T0, U = 3.0, 2455000.0, (0.3, 0.2)


def make(rp=0.08, a=8.0, inc=88.0, n_curves=8, sigma=6e-4, seed=1, flat=False):
    rng = np.random.default_rng(seed)
    curves, levels = [], []
    for k in range(n_curves):
        t = np.linspace(T0 + k * P - 0.25, T0 + k * P + 0.25, 240)
        tau = t - (T0 + k * P)
        m = np.ones_like(t) if flat else mg.transit_flux(tau, P, rp, a, inc, U)
        level = 1000.0 * rng.uniform(0.97, 1.03)
        flux = level * (m + 0.01 * tau - 0.05 * tau ** 2) + level * sigma * rng.normal(size=t.size)
        curves.append((t, flux, np.full(t.size, level * sigma)))
        levels.append(level)
    return curves, levels


def run(curves, a0=7.0):
    fold = ff.Fold(curves, P, T0, U)
    return fold, ff.fit_folded(fold, a0, 0.06)


def test_the_fit_recovers_the_injected_geometry_in_a_second_or_two():
    fold, result = run(make()[0])
    best = result['modes'][0]
    assert result['seconds'] < 30
    assert best['rp'] == pytest.approx(0.08, abs=4 * best['rp_err'] + 1e-4)
    assert best['a'] == pytest.approx(8.0, abs=4 * best['a_err'])
    assert best['inc'] == pytest.approx(88.0, abs=4 * best['inc_err'])
    ok, reasons = ff.trust(result, 7.0, 1.4, 87.0, 17.0)
    assert ok, reasons


def test_a_transit_at_b_zero_has_finite_errors_from_the_profile_in_b():
    """Without the profile the Jacobian is singular at b = 0 and the errors are NaN: a prior could not be set (found by the injection test)."""
    fold, result = run(make(inc=90.0, a=7.0, sigma=3e-3, seed=5)[0])        # a data set whose best fit is exactly b = 0
    best = result['modes'][0]
    assert best['b'] < 0.03 and best['inc'] == pytest.approx(90.0, abs=1e-2)
    assert best['inc_err'] < 20                                                # the Jacobian gave hundreds of degrees there
    assert np.isfinite(best['a_err']) and np.isfinite(best['inc_err']) and best['inc_err'] > 0
    assert best['inc'] <= 90.0 + 1e-6
    # the error is at least the half-range along the degeneracy that the profile found, which the Jacobian alone (zero there) would not give
    prof = best['profile']
    assert best['inc_err'] >= best['inc'] - prof['inc_range'][0] - 1e-9 and best['a_err'] >= best['a'] - prof['a_range'][0] - 1e-9
    assert best['inc_err'] > 0.3


def test_a_curve_with_no_transit_is_not_trusted():
    fold, result = run(make(flat=True)[0])
    ok, reasons = ff.trust(result, 7.0, 1.4, 87.0, 17.0)
    assert not ok and any('flat model' in r or 'no transit' in r for r in reasons), reasons


def test_a_fit_far_from_the_archive_is_not_trusted():
    fold, result = run(make()[0])
    ok, reasons = ff.trust(result, 3.0, 0.6, 87.0, 17.0)         # an archive a/R* of 3 against a fit of 8: more than 3 sigma
    assert not ok and any('archive' in r for r in reasons)


def test_the_proposed_prior_is_never_wider_than_the_archives_and_has_a_floor():
    fold, result = run(make()[0])
    best = result['modes'][0]
    prior = ff.proposed_prior(best, 8.0, 0.05, 88.0, 0.2)           # an archive prior narrower than the fit's: the fit's would be wider, and is cut
    assert prior['a'][1] <= 0.05 and prior['inc'][1] <= 0.2
    wide = ff.proposed_prior(best, 8.0, 5.0, 88.0, 20.0)
    assert wide['a'][1] >= 0.02 * best['a'] and wide['inc'][1] >= 0.5 and wide['ln_volume_a'] > 0


def test_the_closed_form_levels_and_baselines_are_those_that_were_injected():
    curves, levels = make(n_curves=6)
    fold, result = run(curves)
    rows = ff.per_curve(fold, result['modes'][0])
    for row, level, med in zip(rows, levels, fold.level):
        assert row['level'] * med == pytest.approx(level, abs=5 * row['level_err'] * med)      # L times the median flux is the injected level
        assert row['ln_narrowing_level'] > 3                                                  # a prior a few hundred times narrower than TransitFit's
