"""ADR 0063 (validation/verdict/scan_b.py): the scan of the impact parameter of a finished run, on synthetic run folders whose planet is known. The tool is not part of the package."""
import math
import os
import sys

import batman
import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'validation', 'verdict'))

import scan_b  # noqa: E402

PERIOD, U = 1.0, (0.4, 0.2)


def shape(t, k, a, b):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., PERIOD, k, a, math.degrees(math.acos(b / a)), 0., 90., list(U), 'quadratic'
    return batman.TransitModel(p, t).light_curve(p)


def run_folder(folder, truth, said, noise, slope=0., filters=1):
    """A run folder: 12 curves of the planet `truth` (k, a, b) with white noise, and a results table that says `said` (k, a, b) with small errors."""
    rng = np.random.default_rng(1)
    for name in ('output_parameters', 'fitted_lightcurves'):
        (folder / name).mkdir(parents=True)
    t = np.arange(-0.15, 0.15, 2 / 1440)
    for i in range(12):
        flux = shape(t, *truth) * (1 + slope * (i - 5)) + slope * (i - 5) * t + rng.normal(0, noise, len(t))
        pd.DataFrame({'Time': t + i, 'Phase': t / PERIOD, 'Normalised flux': flux, 'Flux uncertainty': noise, 'Best fit curve': 1.}).to_csv(folder / 'fitted_lightcurves' / f't0_f0_e{i}_detrended.csv', index=False)
    k, a, b = said
    rows = [('P', PERIOD, 1e-6), ('a/r*', a, 0.02 * a), ('a/AU', a / 200, 0.02 * a / 200), *[('rp/r*', k, 0.01 * k)] * filters, ('inc', math.degrees(math.acos(b / a)), 1.), ('u0', U[0], .02), ('u1', U[1], .02)]
    pd.DataFrame([dict(Parameter=p, Best=v, Error=e) for p, v, e in rows]).to_csv(folder / 'output_parameters' / 'Complete_results.csv', index=False)
    pd.DataFrame([dict(Parameter='a', Distribution='gaussian', Input_A=truth[1] / 200, Input_B=0.2 * truth[1] / 200), dict(Parameter='inc', Distribution='gaussian', Input_A=88., Input_B=17.6),
                  dict(Parameter='rp', Distribution='uniform', Input_A=0.5 * truth[0], Input_B=1.5 * truth[0])]).to_csv(folder / 'X b Priors.csv', index=False)
    return str(folder)


def test_a_run_at_the_wrong_impact_parameter_is_told_of_a_better_one(tmp_path):
    truth = (0.1, 5., 0.2)
    found = scan_b.scan(run_folder(tmp_path / 'x', truth, (0.107, 3.4, 0.75), 1e-3))
    result = scan_b.compare(found, 4, 2, 9)
    assert result['outcome'] == 'better' and result['delta'] > 50
    assert result['best']['a'] == pytest.approx(5., rel=0.03) and result['best']['k'] == pytest.approx(0.1, rel=0.02) and result['best']['b'] == pytest.approx(0.2, abs=0.15)


def test_a_deep_transit_fitted_right_has_one_solution(tmp_path):
    truth = (0.1, 5., 0.5)
    result = scan_b.compare(scan_b.scan(run_folder(tmp_path / 'x', truth, truth, 5e-4)), 4, 2, 9)
    assert result['outcome'] == 'only' and result['a'][0] < 5. < result['a'][1] and result['b'][1] - result['b'][0] < 0.15


def test_a_shallow_transit_has_others_and_the_prior_narrows_them(tmp_path):
    truth = (0.0175, 4.5, 0.2)
    found = scan_b.scan(run_folder(tmp_path / 'x', truth, truth, 1.5e-4))
    with_prior, alone = scan_b.compare(found, 4, 2, 9), scan_b.compare(found, 4, 2, 9, 'rows_no_prior')
    assert with_prior['outcome'] == alone['outcome'] == 'as good'
    assert alone['a'][0] < with_prior['a'][0] - 0.2 and alone['b'][1] > with_prior['b'][1]


def test_the_level_and_baseline_of_a_curve_do_not_matter_unless_they_are_held(tmp_path):
    truth = (0.05, 5., 0.4)
    flat, tilted = (run_folder(tmp_path / name, truth, truth, 2e-4, slope) for name, slope in (('flat', 0.), ('tilted', 1e-3)))
    rows = [scan_b.compare(scan_b.scan(folder), 4, 2, 9) for folder in (flat, tilted)]
    assert rows[1]['a'] == pytest.approx(rows[0]['a'], rel=0.02) and rows[1]['k'] == pytest.approx(rows[0]['k'], rel=0.01)
    assert scan_b.scan(tilted, baseline=False)['scale'] > 2 * scan_b.scan(tilted)['scale']


def test_the_errors_are_rescaled_by_the_scatter(tmp_path):
    truth = (0.05, 5., 0.4)
    folder = run_folder(tmp_path / 'x', truth, truth, 4e-4)
    for path in (tmp_path / 'x' / 'fitted_lightcurves').iterdir():
        d = pd.read_csv(path)
        d['Flux uncertainty'] /= 3
        d.to_csv(path, index=False)
    assert scan_b.scan(folder)['scale'] == pytest.approx(3, rel=0.35)


def test_a_run_it_does_not_cover_says_why(tmp_path):
    truth = (0.1, 5., 0.2)
    assert scan_b.scan(run_folder(tmp_path / 'two', truth, truth, 1e-3, filters=2)) == {'skipped': 'more than one filter'}
    assert scan_b.scan(run_folder(tmp_path / 'none', truth, (0.1, 5., 1.2), 1e-3)) == {'skipped': 'the run has no transit'}


def test_the_transit_is_never_longer_than_the_bound_that_the_model_is_cut_at():
    t = np.arange(-0.5, 0.5, 2e-5)
    for k, a, b in ((0.1, 3., 0.), (0.02, 1.5, 0.9), (0.2, 8., 0.7)):
        dark = np.abs(t[shape(t, k, a, b) < 1])
        assert dark.max() < scan_b.longest_half(PERIOD, k, a)
