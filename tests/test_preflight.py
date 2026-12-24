"""ADR 0054: is the transit in the data, before the fit? Real curves of WASP-43 b, curves of known depth, and what a run says and leaves behind."""
import glob
import json
import os
import shutil

import numpy as np
import pandas as pd
import pytest

from firefly.analysis import preflight
from firefly.analysis.fast_fit import transit_flux
from firefly.analysis.preflight import MIN_SNR, contacts, curve_depth, judge, measure, read_curves
from firefly.analysis.ephemeris import transit_shape
from firefly.config import FitConfig
from firefly.retrieval import Retrieval
from firefly.utils.constants import AU_IN_SOLAR_RADII

FIXTURES = os.path.join(os.path.dirname(__file__), 'fixtures')
WASP43 = dict(rp=0.1595, a=4.83, inc=82.03)          # A-thano et al., arXiv:2604.05907, as tests/test_ephemeris.py uses them
P43, T43 = 0.81347406, 2457423.44976
P, T0, A, INC, RP = 3.0, 2458000.0, 8.0, 88.0, 0.08


def made(scale=1.0, n=8, sigma=3e-4, red=0.0, jump=0.0, seed=4):
    '''`n` curves whose transit is `scale` times as deep as the shape's, with white noise, and red noise and a scatter of the depth between curves if asked.'''
    rng, out = np.random.default_rng(seed), []
    for k in range(n):
        t = np.linspace(T0 + k * P - .25, T0 + k * P + .25, 240)
        dip = 1 - transit_flux(t - T0 - k * P, P, RP, A, INC, (0.35, 0.25))
        flux = 1 - dip * (scale + jump * (-1) ** k) + .01 * (t - t.mean()) + sigma * rng.normal(size=t.size) + red * np.sin(t * 150 + k)
        out.append((t, 1000 * flux, np.full(t.size, 1000 * sigma)))
    return out


def test_real_transits_of_wasp43b_are_found_at_the_published_depth():
    curves = read_curves(sorted(glob.glob(os.path.join(FIXTURES, 'wasp43b_tess', 'transit_*.csv'))))
    found = measure(curves, T43, P43, **WASP43)
    assert found['curves'] == 4 and found['snr'] > 50 and found['depth'] == pytest.approx(1, abs=0.05) and judge(found, .25, 2.25) == ''
    late = measure(curves, T43 + 0.045, P43, **WASP43)              # an ephemeris that is an hour out: the same curves, and the depth is not there
    assert late is None or late['depth'] < 0.5


@pytest.mark.parametrize('scale', [0.5, 1.0, 1.6])
def test_a_known_depth_is_measured_within_its_error(scale):
    pulls = [(m['depth'] - scale) / m['error'] for m in (measure(made(scale, seed=s), T0, P, RP, A, INC) for s in range(40))]
    assert abs(np.mean(pulls)) < 0.5 and 0.6 < np.std(pulls) < 1.4


def test_no_transit_is_not_found_and_says_so():
    snrs = [measure(made(0., seed=s), T0, P, RP, A, INC)['snr'] for s in range(40)]
    assert max(np.abs(snrs)) < 4
    words = judge(measure(made(0.), T0, P, RP, A, INC), .25, 2.25)
    assert 'no transit can be seen at the predicted times' in words and str(MIN_SNR) in words


def test_red_noise_and_a_depth_that_varies_make_the_error_larger():
    white = measure(made(), T0, P, RP, A, INC)['error']
    assert measure(made(red=1e-3), T0, P, RP, A, INC)['error'] > 2 * white
    assert measure(made(jump=0.3), T0, P, RP, A, INC)['error'] > 3 * white
    t, f, e = made(n=1)[0]                                            # errors that are half the scatter are doubled
    shape = transit_shape(P, RP, A, INC)
    assert curve_depth(t, f, e / 2, T0, contacts(shape), shape)[1] == pytest.approx(curve_depth(t, f, e, T0, contacts(shape), shape)[1], rel=0.15)
    t, f, e = made(n=1, red=1e-3)[0]                                  # errors so large that chi-squared sees nothing: only the binned scatter knows of the red noise
    quiet = made(n=1)[0]
    assert curve_depth(t, f, 4 * e, T0, contacts(shape), shape)[1] > 1.4 * curve_depth(*quiet[:2], 4 * e, T0, contacts(shape), shape)[1]


def test_the_limit_on_the_signal_to_noise_is_the_published_one():
    assert MIN_SNR == 7.1                                             # Sullivan et al. 2015, arXiv:1506.03845, the paragraph of Fig. 15
    assert 'no transit can be seen' in judge(dict(depth=1., error=1 / 7.0, snr=7.0), .25, 2.25) and judge(dict(depth=1., error=1 / 7.2, snr=7.2), .25, 2.25) == ''


def test_the_depth_must_be_one_the_prior_can_reach():
    found = dict(depth=2.5, error=0.05, snr=50.)
    assert 'allowed by the prior on Rp/R* (0.25 to 2.25)' in judge(found, .25, 2.25)
    assert judge({**found, 'error': 0.1, 'snr': 25.}, .25, 2.25) == ''          # 2.5 of its errors outside: not enough to say so
    assert 'graze the star' in judge(dict(depth=0.1, error=0.01, snr=10.), .25, 2.25)
    assert judge(dict(depth=0.22, error=0.02, snr=11.), .25, 2.25) == ''
    assert 'no transit' in judge(dict(depth=float('nan'), error=1., snr=float('nan')), .25, 2.25)


def test_a_shape_that_misses_the_star_and_curves_with_no_transit_in_them_give_nothing():
    assert measure(made(), T0, P, RP, A, 70.0) is None
    t, f, e = made(n=1)[0]
    assert measure([(t[:40], f[:40], e[:40])], T0, P, RP, A, INC) is None and measure([], T0, P, RP, A, INC) is None
    assert contacts(transit_shape(P, RP, A, 90.0)) == pytest.approx(P * 1440 / np.pi * np.arcsin(1.08 / 8))


class Curves:
    '''What check_transit reads of a CurveSet.'''
    def __init__(self, curves, meta=None):
        self.curves, self.meta = curves, meta or {}


def run(tmp_path, monkeypatch, sets, meta=None, **settings):
    '''A run whose filter i has the curves sets[i]; returns (run, what check_transit returned).'''
    monkeypatch.chdir(tmp_path)
    config = FitConfig(**settings)
    config.resolve()
    r = Retrieval('X b', config)
    r.host_r = (1.0, 0.05)
    (tmp_path / r.exo_folder).mkdir(parents=True)
    a = A / AU_IN_SOLAR_RADII
    pd.DataFrame([['P', 'gaussian', P, 1e-5, None], ['t0', 'gaussian', T0, 1e-3, None], ['a', 'gaussian', a, a * .2, None], ['inc', 'gaussian', INC, 17., None], ['rp', 'uniform', RP / 2, RP * 1.5, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(r.priors_csv, index=False)
    paths = []
    for i, curves in enumerate(sets):
        for k, (t, f, e) in enumerate(curves):
            paths.append((str(tmp_path / f'f{i}_{k}.csv'), i))
            pd.DataFrame({'Time': t, 'Flux': f, 'Flux_err': e}).to_csv(paths[-1][0], index=False)
    return r, r.check_transit(Curves(paths, {paths[k][0]: v for k, v in (meta or {}).items()}), ['TESS', 'JWST NIRISS'][:len(sets)])


def test_a_run_says_it_once_for_each_filter_and_changes_nothing(tmp_path, monkeypatch, capsys):
    r, out = run(tmp_path, monkeypatch, [made(), made(0., seed=9)], mission=['tess', 'jwst'])
    lines = [l for l in capsys.readouterr().out.splitlines() if l]
    assert lines[0].startswith('Transit in the data: TESS, depth 1.0') and lines[0].endswith('from 8 curves, lasting 3.03 h.')
    assert ' '.join(lines[1:]).startswith('Warning: JWST NIRISS: no transit can be seen')
    saved = json.load(open(tmp_path / r.exo_folder / 'preflight.json'))
    assert [row['label'] for row in saved] == ['TESS', 'JWST NIRISS'] and saved == out and saved[0]['warning'] == '' and saved[1]['warning']


def test_the_limits_of_the_depth_come_from_the_prior_on_the_radius(tmp_path, monkeypatch, capsys):
    run(tmp_path, monkeypatch, [made(2.6)])
    assert 'allowed by the prior on Rp/R* (0.25 to 2.25)' in ' '.join(capsys.readouterr().out.split())


def test_curves_that_are_not_to_be_timed_are_left_out(tmp_path, monkeypatch, capsys):
    r, out = run(tmp_path, monkeypatch, [made(n=2)], meta={0: dict(timed=False), 1: dict(timed=False)})
    assert out == [] and capsys.readouterr().out == ''


def test_a_failure_there_never_stops_a_run(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(preflight, 'measure', lambda *a: 1 / 0)
    _, out = run(tmp_path, monkeypatch, [made(n=1)])
    assert out == [] and 'Unable to check whether the transit is in the data (ZeroDivisionError' in capsys.readouterr().out


@pytest.mark.parametrize('snr, words', [(124., 'The transit is present in the data (S/N 124 at the predicted times)'), (2.1, 'The transit was also not significant in the data before the fit (S/N 2.1, below the 7.1 required)'), (None, '')])
def test_the_verdict_on_a_fit_that_lost_its_transit_says_if_it_was_there(tmp_path, snr, words):
    from firefly.analysis.verdict import FAILED, gather
    from firefly.analysis.verdict import judge as verdict
    folder = tmp_path / 'KELT-11 b'
    shutil.copytree(os.path.join(FIXTURES, 'verdict', 'no_transit', 'KELT-11 b'), folder)
    before = verdict(gather(str(folder)))
    if snr is not None:
        (folder / 'preflight.json').write_text(json.dumps([{'snr': 1.0}, {'snr': snr}]))
    after = verdict(gather(str(folder)))
    assert after['grade'] == FAILED and after['reasons'][:len(before['reasons'])] == before['reasons']
    assert (words in after['reasons'][-1] and len(after['reasons']) == len(before['reasons']) + 1) if snr is not None else after == before


def test_the_verdict_on_a_sound_fit_does_not_mention_it(tmp_path):
    from firefly.analysis.verdict import CLEAR, gather
    from firefly.analysis.verdict import judge as verdict
    folder = tmp_path / 'KELT-11 b'
    shutil.copytree(os.path.join(FIXTURES, 'verdict', 'transit', 'KELT-11 b'), folder)
    (folder / 'preflight.json').write_text(json.dumps([{'snr': 124.}]))
    v = verdict(gather(str(folder)))
    assert v['grade'] == CLEAR and v['reasons'] == []


def test_the_line_is_green_and_the_warning_yellow_on_a_terminal():
    from firefly.console.styling import LineStyler
    style = LineStyler().style
    assert style('Transit in the data: TESS, depth 1.02 +- 0.01 of the expected, S/N 146 from 21 curves.') == 'green'
    assert style('Warning: TESS: no transit can be seen at the predicted times (S/N 2.1, under 7.1)') == 'bold yellow'


@pytest.mark.parametrize('factor, said', [(1.2, True), (0.8, True), (1.04, False)])
def test_a_run_says_how_long_the_transits_last_and_when_the_archive_does_not_agree(factor, said, tmp_path, monkeypatch, capsys):
    """ADR 0071: the archive's stated duration is compared with the one in the data; the priors are not touched."""
    r, out = run(tmp_path, monkeypatch, [made()])
    truth = contacts(transit_shape(P, RP, A, INC))
    assert out[0]['duration'] == pytest.approx(truth, rel=0.03) and out[0]['duration_error'] > 0 and 'The archive gives' not in capsys.readouterr().out
    table = pd.concat([pd.read_csv(r.priors_csv), pd.DataFrame([dict(Parameter='t14', Input_A=truth * factor)])])
    table.to_csv(r.priors_csv, index=False)
    before = open(r.priors_csv).read()
    r.check_transit(Curves([(p, 0) for p in sorted(glob.glob(str(tmp_path / 'f0_*.csv')))], {}), ['TESS'])
    words = ' '.join(capsys.readouterr().out.split())
    assert (f'The archive gives a duration of {truth * factor / 60:.2f} h' in words) is said and open(r.priors_csv).read() == before


def test_a_duration_that_cannot_be_measured_never_stops_a_run(tmp_path, monkeypatch, capsys):
    from firefly.analysis import duration
    monkeypatch.setattr(duration, 'measure', lambda *a: 1 / 0)
    r, out = run(tmp_path, monkeypatch, [made()])
    words = ' '.join(capsys.readouterr().out.split())
    assert out[0]['snr'] > 100 and 'duration' not in out[0] and 'Unable to measure the duration of the transit (ZeroDivisionError' in words and 'Transit in the data: TESS' in words
