"""
ADR 0042, criterion A: the closed-form marginal likelihood of the prototype in validation/marginal/ is the integral over the level and baseline, and differs
from the profile (least-squares only) likelihood by a small term. Synthetic problems, no network, no TransitFit.
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'validation', 'marginal'))
import marginal as mg  # noqa: E402


def one_curve(seed=3, n=90, k_true=0.1):
    rng = np.random.default_rng(seed)
    t = 2458000.0 + np.sort(rng.uniform(-0.12, 0.12, n))
    sig = np.full(n, 8e-4)
    tau = t - 2458000.0
    m = mg.transit_flux(tau, 3.0, k_true, 8.0, 88.0, (0.4, 0.2))
    f = 1.02 * m + 0.01 * tau + 0.05 * tau ** 2 + sig * rng.normal(size=n)
    return t, f, sig


def numeric_ln_marginal(data, theta, half_width=12.0, grid=121):
    """The integral over (L, a1) of exp(-chi2/2) on a grid (a first-order baseline: two linear parameters), as a log."""
    P, t0, rp, a, inc, u = theta
    x = ((data.t - t0) / P + 0.5) % 1.0 - 0.5
    tau = x * P
    m = mg.transit_flux(tau, P, rp, a, inc, u)
    A = np.column_stack([m, tau])
    N = A.T @ (data.w[:, None] * A)
    b = A.T @ (data.w * data.f)
    c_hat = np.linalg.solve(N, b)
    sd = np.sqrt(np.diag(np.linalg.inv(N)))
    g0 = np.linspace(c_hat[0] - half_width * sd[0], c_hat[0] + half_width * sd[0], grid)
    g1 = np.linspace(c_hat[1] - half_width * sd[1], c_hat[1] + half_width * sd[1], grid)
    chi2 = np.empty((grid, grid))
    for i, l in enumerate(g0):
        r = data.f[None, :] - l * m[None, :] - g1[:, None] * tau[None, :]
        chi2[i] = np.sum(data.w * r * r, axis=1)
    chi2_min = chi2.min()
    cell = (g0[1] - g0[0]) * (g1[1] - g1[0])
    return -0.5 * chi2_min + np.log(np.sum(np.exp(-0.5 * (chi2 - chi2_min))) * cell)


def test_the_closed_form_is_the_integral_over_the_nuisance_parameters_up_to_a_constant():
    t, f, s = one_curve()
    data = mg.Data([(t, f, s)], order=1)
    u = (0.4, 0.2)
    thetas = [(3.0, 2458000.0, 0.10, 8.0, 88.0, u), (3.0, 2458000.0, 0.09, 8.3, 87.0, u), (3.0, 2458000.001, 0.11, 7.6, 89.0, u)]
    closed = np.array([mg.ln_marginal(data, th[0], th[1], th[2], th[3], th[4], th[5]) for th in thetas])
    numeric = np.array([numeric_ln_marginal(data, th) for th in thetas])
    # differences between two theta values must agree: the constant (2 pi) cancels
    assert (closed[1] - closed[0]) == pytest.approx(numeric[1] - numeric[0], abs=2e-3)
    assert (closed[2] - closed[0]) == pytest.approx(numeric[2] - numeric[0], abs=2e-3)


def test_the_profile_likelihood_differs_from_the_marginal_by_a_determinant_term_that_varies_with_theta_but_only_slightly():
    """Exact, and small: across a transit from nothing to Rp/R* = 0.4 the term moves by under 0.1, against chi-squared differences of 1e4 and more."""
    t, f, s = one_curve(k_true=0.3)
    data = mg.Data([(t, f, s)], order=1)
    u = (0.4, 0.2)
    a = dict(P=3.0, t0=2458000.0, rp=0.40, a=8.0, inc=89.5, u=u)
    b = dict(a, rp=0.02)
    d_marg = mg.ln_marginal(data, **a) - mg.ln_marginal(data, **b)
    d_prof = mg.ln_marginal(data, profile=True, **a) - mg.ln_marginal(data, profile=True, **b)
    term = abs(d_marg - d_prof)
    assert 0.01 < term < 0.2                                                    # not zero, and not large: the profile would give almost the same posterior
    numeric = numeric_ln_marginal(data, (3.0, 2458000.0, 0.40, 8.0, 89.5, u)) - numeric_ln_marginal(data, (3.0, 2458000.0, 0.02, 8.0, 89.5, u))
    assert d_marg == pytest.approx(numeric, abs=2e-3) and abs(d_prof - numeric) > 0.01      # the integral is the closed form, not the profile


def test_the_vectorised_likelihood_equals_a_curve_by_curve_loop():
    curves = [one_curve(seed=s, n=70 + 5 * s) for s in range(1, 5)]
    data = mg.Data(curves, order=2)
    u = (0.4, 0.2)
    got = mg.ln_marginal(data, 3.0, 2458000.0, 0.1, 8.0, 88.0, u, scale=1.3)
    total = 0.0
    for t, f, s in curves:
        med = np.median(f)
        f, s = f / med, s / med
        tau = ((t - 2458000.0) / 3.0 + 0.5) % 1.0 - 0.5
        tau = tau * 3.0
        m = mg.transit_flux(tau, 3.0, 0.1, 8.0, 88.0, u)
        A = np.column_stack([m, tau, tau ** 2]) / (1.3 * s)[:, None]
        c, *_ = np.linalg.lstsq(A, f / (1.3 * s), rcond=None)
        chi2 = float(np.sum((f / (1.3 * s) - A @ c) ** 2))
        total += -len(f) * np.log(1.3) - 0.5 * chi2 + 3 * np.log(1.3) - 0.5 * (np.linalg.slogdet(A.T @ A)[1] + 2 * 3 * np.log(1.3))
    assert got == pytest.approx(total, rel=1e-9)


def test_a_planet_that_misses_the_star_gives_a_finite_flat_model_likelihood_worse_than_a_real_transit():
    t, f, s = one_curve()
    data = mg.Data([(t, f, s)], order=2)
    u = (0.4, 0.2)
    flat = mg.ln_marginal(data, 3.0, 2458000.0, 0.10, 8.0, 80.0, u)             # b = 1.4: no transit
    real = mg.ln_marginal(data, 3.0, 2458000.0, 0.10, 8.0, 88.0, u)
    assert np.isfinite(flat) and real > flat + 50
    assert mg.ln_marginal(data, 3.0, 2458000.0, 0.10, 8.0, 79.0, u) == pytest.approx(flat)     # the same for every theta on the plateau
