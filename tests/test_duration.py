"""
The duration of the transit from the lightcurves alone (ADR 0071, step 1): `firefly.analysis.duration`, the line before the fit and the reason in the verdict.
"""
import json
import math
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import pytest

from firefly.analysis import duration, verdict
from firefly.analysis.ephemeris import transit_shape

P, T0 = 3.1, 2459000.


def curves(k=0.1, a=8., b=0.3, n=8, sigma=4e-4, u=(0.35, 0.25), step=2., reach=6., seed=3, slope=0.002):
    """`n` transits of a planet with noise and a sloping baseline, `reach` hours on either side, a point every `step` minutes; and the true duration in minutes."""
    rng, out = np.random.default_rng(seed), []
    inc = math.degrees(math.acos(b / a))
    shape = transit_shape(P, k, a, inc, u)
    for i in range(n):
        shape.t0 = T0 + i * P
        t = shape.t0 + np.arange(-reach / 24, reach / 24, step / 1440)
        flux = batman.TransitModel(shape, t).light_curve(shape) * (1 + slope * (t - shape.t0)) * 1000 * (1 + 0.01 * i)
        out.append((t, flux * (1 + rng.normal(0, sigma, len(t))), np.full(len(t), sigma * 1000)))
    return out, duration.of_geometry(P, k, a, inc)


@pytest.mark.parametrize('k, a, b', [(0.1, 8., 0.3), (0.15, 5., 0.), (0.03, 12., 0.5), (0.12, 7., 0.75), (0.08, 3.5, 0.2)])
@pytest.mark.parametrize('u', [(0.35, 0.25), (0.1, 0.1), (0.5, 0.2)])
def test_it_is_the_duration_that_was_put_in_whatever_the_first_idea_and_the_limb_darkening(k, a, b, u):
    data, truth = curves(k, a, b, u=u, sigma=2e-4)
    for first in (1., 1 / 1.5, 1.5):
        found = duration.measure(data, P, T0, truth * first)
        assert abs(found['duration'] / truth - 1) < max(0.03, 3 * found['error'] / truth)
    assert found['curves'] == 8 and found['snr'] > 20


def test_the_error_grows_with_the_noise_and_is_what_the_scatter_says():
    got = []
    for seed in range(12):
        data, truth = curves(0.06, sigma=1e-3, seed=seed)
        found = duration.measure(data, P, T0, truth)
        got.append((found['duration'] - truth, found['error']))
    gaps, errors = np.array(got).T
    assert 0.4 < np.std(gaps) / np.median(errors) < 2.0 and np.median(errors) > 3 * duration.measure(curves(0.06, sigma=2e-4)[0], P, T0, truth)['error']


def test_a_limb_darkened_transit_reads_short_and_is_put_right():
    assert 0.85 < duration.reading(0.1, 0.3)[0] < 0.9 and duration.reading(0.1, 0.9)[0] < duration.reading(0.1, 0.3)[0]
    length, share, depth = duration.reading(0.12, 0.7)
    assert duration.straighten(100 * length, share, depth) == pytest.approx(100, rel=0.01)


def test_long_exposures_and_curves_without_a_transit_give_nothing():
    assert duration.measure(curves(step=20.)[0], P, T0, 120.) is None and duration.measure([], P, T0, 120.) is None
    flat = [(t, np.full(len(t), 1000.) + np.random.default_rng(1).normal(0, .4, len(t)), e) for t, _, e in curves()[0]]
    found = duration.measure(flat, P, T0, 120.)
    assert found is None or found['snr'] < 7


def test_both_the_share_and_the_errors_must_be_passed():
    data = dict(duration=100., error=1.)
    assert duration.differs(106., data) and duration.differs(94., data) and not duration.differs(104.9, data)
    assert not duration.differs(106., dict(duration=100., error=2.5)) and not duration.differs(106., data, error=3.) and not duration.differs(108., data, duration.STATED)


def test_the_duration_of_an_eccentric_orbit_is_shorter_by_g():
    e, w = 0.5, 90.
    g = (1 + e) / math.sqrt(1 - e ** 2)
    assert duration.of_geometry(P, 0.1, 8., 90., e, w) == pytest.approx(duration.of_geometry(P, 0.1, 8. * g, 90.), rel=1e-6) and math.isnan(duration.of_geometry(P, 0.1, 8., 70.))


def finished(folder, a=8., inc=87.85, ecc=None, measured=None, k=(0.1,)):
    """A run folder with results and a preflight file, as `gather` reads them."""
    (folder / 'output_parameters').mkdir(parents=True)
    rows = [('P', '-', P, 1e-6), ('a/r*', '-', a, 0.05), ('inc', '-', inc, 0.1)] + [('rp/r*', i, v, 0.0005) for i, v in enumerate(k)] + ([('ecc', '-', ecc[0], 0.), ('w', '-', ecc[1], 0.)] if ecc else [])
    pd.DataFrame([dict(Parameter=p, Telescope='-', Filter=f, Epoch='-', Best=b, Error=e) for p, f, b, e in rows]).to_csv(folder / 'output_parameters' / 'Complete_results.csv', index=False)
    (folder / 'preflight.json').write_text(json.dumps([dict(filter=i, snr=100., **({'duration': m, 'duration_error': 0.5} if m else {})) for i, m in enumerate(measured)]))
    return verdict.judge(verdict.gather(str(folder))), verdict.gather(str(folder))


def test_a_fit_of_another_duration_is_questionable_and_says_both(tmp_path):
    truth = duration.of_geometry(P, 0.1, 8., 87.85)
    found, facts = finished(tmp_path / 'wrong', measured=[truth / 1.12])
    assert found['grade'] == verdict.CAUTION and f'lasts {truth / 60:.2f} h' in found['reasons'][0] and f'last {truth / 1.12 / 60:.2f} +- 0.01 h' in found['reasons'][0] and facts['duration'][0] == pytest.approx(truth)
    for name, minutes in (('right', truth), ('near', truth * 1.04), ('none', None)):
        assert 'duration' in (facts := finished(tmp_path / name, measured=[minutes])[1]) or minutes is None
        assert not any('lasts' in r for r in verdict.judge(facts)['reasons'])


def test_the_filter_that_is_furthest_off_decides_and_an_eccentric_fit_is_judged_as_one(tmp_path):
    truth = duration.of_geometry(P, 0.1, 8., 87.85)
    assert finished(tmp_path / 'two', measured=[truth, truth * 1.2], k=(0.1, 0.1))[1]['duration'][1] == pytest.approx(truth * 1.2)
    bent = duration.of_geometry(P, 0.1, 8., 87.85, 0.4, 60.)
    assert finished(tmp_path / 'ecc', ecc=(0.4, 60.), measured=[bent])[0]['grade'] == verdict.CLEAR and finished(tmp_path / 'circle', measured=[bent])[0]['grade'] == verdict.CAUTION


def test_a_nearly_grazing_transit_is_still_measured():
    data, truth = curves(0.12, 7., 0.95, sigma=2e-4)
    assert abs(duration.measure(data, P, T0, truth)['duration'] / truth - 1) < 0.08


@pytest.mark.parametrize('late', [-12., 4., 25.])
def test_a_transit_that_is_not_at_the_predicted_time_is_not_read_as_a_longer_one(late):
    """The saved JWST fits of WASP-39 b, whose priors were minutes off, were read as 318 minutes instead of 172 (2026-12-23)."""
    data, truth = curves(0.145, 11.4, 0.45, n=1, sigma=2e-4, step=1.)
    found = duration.measure(data, P, T0 - late / 1440, truth)
    assert found['duration'] == pytest.approx(truth, rel=0.03) and found['late'] == pytest.approx(late, abs=0.5)


def test_noise_that_is_correlated_makes_the_error_larger():
    data, truth = curves(0.1, sigma=3e-4)
    slow = [(t, f * (1 + 4e-4 * np.sin(2 * np.pi * (t - t[0]) * 24 / 0.7 + i)), e) for i, (t, f, e) in enumerate(data)]
    quiet, loud = duration.measure(data, P, T0, truth), duration.measure(slow, P, T0, truth)
    assert loud['error'] > 1.5 * quiet['error'] and abs(loud['duration'] - truth) < 4 * loud['error']
