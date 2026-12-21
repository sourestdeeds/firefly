"""
Firefly's timing code on real ground-based light curves of WASP-127 b it has never seen.

Data: the six SPEARNET light curves of Hayes et al. (2024, MNRAS 527, 4936, arXiv:2103.12139), as published in
the VizieR catalogue J/MNRAS/527/4936 (tests/fixtures/README.md says what was done to them). They are
**independent data**: Firefly did not produce them and none of its settings were chosen on them.

What is compared: the earlier published ephemeris of Chen et al. (2018) as quoted in Table 3 of the paper (read from
the raw text of the arXiv PDF; docs/reference-values.csv). Criteria, written before the first run of this file:

1. Each of the four full transits, timed by `fit_midtime` with a fixed shape taken from that table, is within 3
   sigma of the time Chen et al.'s ephemeris predicts (their errors and ours combined) and within 5 minutes.
2. The TNT i' and TRT-GAO R curves of the same night time the same transit: they agree within 3 sigma.
3. The two partial transits (egress only, ingress only) are not timed: they come back with a reason, not a time.
4. `data_ephemeris` on the four full transits gives a period within 3 sigma of Chen et al.'s (errors combined).

These check Firefly's code against published numbers; they do not check the paper's own fit of these data (see
docs/reference-values.csv for its values, kept for a full fit).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.analysis.ephemeris import data_ephemeris, fit_midtime

FIXTURES = Path(__file__).parent / 'fixtures' / 'wasp127b_spearnet'

# Table 3 of Hayes et al., the Chen et al. (2018) column (value, error)
CHEN_P = (4.17807015, 5.7e-7)
CHEN_T0 = (2457248.741276, 6.8e-5)
CHEN_INC = 87.88
CHEN_A = 7.846
# Table 3, SPEARNET coupled fit, i' band: the depth of the transit
RP = 0.1007

FULL = ['2017-02-15_tnti', '2017-02-15_trtgaor', '2018-02-26_tntr', '2019-03-30_tnt2u']
PARTIAL = ['2017-03-21_promptr', '2019-03-09_tnt1u']


def duration_minutes():
    """Transit duration from the circular-orbit formula, with the shape numbers above."""
    b = CHEN_A * np.cos(np.radians(CHEN_INC))
    return CHEN_P[0] / np.pi * np.arcsin(np.sqrt((1 + RP) ** 2 - b ** 2) / (CHEN_A * np.sin(np.radians(CHEN_INC)))) * 1440


def load(name):
    d = pd.read_csv(FIXTURES / f'{name}.csv')
    return d.Time.to_numpy(float), d.Flux.to_numpy(float), d.e_Flux.to_numpy(float)


def predicted(epoch):
    """Chen et al.'s transit time at `epoch` and its error, in days."""
    return (CHEN_T0[0] + epoch * CHEN_P[0], np.hypot(CHEN_T0[1], epoch * CHEN_P[1]))


def epoch_of(time):
    return int(round((np.median(time) - CHEN_T0[0]) / CHEN_P[0]))


def time_it(name):
    t, f, e = load(name)
    epoch = epoch_of(t)
    return epoch, fit_midtime(t, f, e, predicted(epoch)[0], duration_minutes(), CHEN_P[0], RP, CHEN_A, CHEN_INC)


@pytest.mark.parametrize('name', FULL)
def test_a_full_transit_is_timed_where_the_published_ephemeris_puts_it(name):
    epoch, fit = time_it(name)
    assert not isinstance(fit, str), fit
    expected, error = predicted(epoch)
    gap = fit.time - expected
    assert abs(gap) < 3 * np.hypot(fit.error, error), f'{gap * 86400:.0f} s'
    assert abs(gap) * 1440 < 5, f'{gap * 86400:.0f} s'


def test_two_telescopes_time_the_same_transit_alike():
    (_, tnt), (_, trt) = time_it('2017-02-15_tnti'), time_it('2017-02-15_trtgaor')
    assert abs(tnt.time - trt.time) < 3 * np.hypot(tnt.error, trt.error)


@pytest.mark.parametrize('name', PARTIAL)
def test_a_partial_transit_is_not_given_a_time(name):
    epoch, fit = time_it(name)
    assert isinstance(fit, str) and 'does not reach both sides' in fit


def test_the_data_ephemeris_of_the_four_full_transits_agrees_with_the_published_period():
    curves = [(n, *load(n), True) for n in FULL + PARTIAL]
    result = data_ephemeris(curves, CHEN_T0[0], CHEN_P[0], duration_minutes(), RP, CHEN_A, CHEN_INC)
    assert result.ok, result.reason
    gap = result.fit.P - CHEN_P[0]
    assert abs(gap) < 3 * np.hypot(result.fit.P_error, CHEN_P[1]), f'{gap:.2e} d'
    assert {r['label'] for r in result.rows if r['time'] is not None} == set(FULL)
