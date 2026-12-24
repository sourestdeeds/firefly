"""
The data-driven ephemeris (ADR 0015), on the real curves in tests/fixtures and on synthetic curves
with a known answer.
"""
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import pytest

from firefly.analysis.ephemeris import (MIN_EPOCHS, DataEphemeris, covers_the_transit, data_ephemeris,
                               fit_midtime, linear_ephemeris, shape_from_priors, transit_shape)

FIX = Path(__file__).parent / 'fixtures'
# What a run starts from, as its priors table and console printed them (2026-12-07; for
# WASP-43 b and HAT-P-26 b the NASA archive): the raw archive epoch, period, duration, host
# radius and priors. The tests use these and the same shape function as the pipeline.
WASP43 = dict(t0=2455528.86774, P=0.813475, sigma_P=1e-6, t14=69.552, host_r=0.6,
              priors=pd.DataFrame([['a', 0.0142], ['inc', 82.6], ['rp', 0.07964108095250001]],
                                  columns=['Parameter', 'Input_A']).assign(
                  Input_B=[0.0028, 16.52, 0.23892324285750005]))
HATP26 = dict(t0=2456901.0595, P=4.23452, sigma_P=1.5e-5, t14=147.312, host_r=0.87,
              priors=pd.DataFrame([['a', 0.04748], ['inc', 88.6], ['rp', 0.0372072]],
                                  columns=['Parameter', 'Input_A']).assign(
                  Input_B=[0.009496, 17.72, 0.111622]))
PAPER_43_P = (0.81347406, 1e-8)             # A-thano et al., arXiv:2604.05907, Eq. 3
PAPER_26_P = (4.234503, 1e-6)               # A-thano et al., arXiv:2303.03610, Eq. 3


def archive_run(planet, curves, shape=None):
    """data_ephemeris with a run's own starting values and shape (or a given one)."""
    shape = shape or shape_from_priors(planet['priors'], planet['host_r'])
    return data_ephemeris(curves, planet['t0'], planet['P'], planet['t14'], *shape)


def curves_of(folder, pattern, hst=()):
    out = []
    for path in sorted((FIX / folder).glob(pattern)):
        d = pd.read_csv(path)
        flux_err = [c for c in d.columns if c.lower().startswith('flux') and 'err' in c.lower()][0]
        out.append((path.name, d.Time.values, d.Flux.values, d[flux_err].values,
                    not path.name.startswith(tuple(hst)) if hst else True))
    return out


@pytest.fixture(scope='module')
def wasp43():
    return curves_of('wasp43b_tess', 'transit_*.csv')


@pytest.fixture(scope='module')
def all_missions():
    return curves_of('hatp26b_all_missions', 't0_f*_e*.csv', hst=('t0_f8',))


def test_the_production_shape_is_read_from_the_priors():
    rp, a, inc = shape_from_priors(HATP26['priors'], HATP26['host_r'])
    assert np.isclose(rp, 0.0744, atol=1e-4) and np.isclose(a, 11.74, atol=0.02) and inc == 88.6


def test_a_mid_time_agrees_with_the_one_transitfit_fitted(wasp43):
    expected = pd.read_csv(FIX / 'wasp43b_tess' / 'expected_tmid.csv').set_index('file')
    t0, P, t14 = WASP43['t0'], WASP43['P'], WASP43['t14']
    shape = shape_from_priors(WASP43['priors'], WASP43['host_r'])
    for name, time, flux, err, _ in wasp43:
        # start from the archive ephemeris, not from the fit
        centre = t0 + round((expected.loc[name, 'tmid_fitted'] - t0) / P) * P
        fit = fit_midtime(time, flux, err, centre, t14, P, *shape)
        assert not isinstance(fit, str), (name, fit)
        gap = (fit.time - expected.loc[name, 'tmid_fitted']) * 86400
        assert abs(gap) < 60 and abs(gap) < 3 * fit.error * 86400, (name, gap)  # measured -20 to +16 s
        assert 10 < fit.error * 86400 < 40 and 0.8 < fit.chi2r < 1.2             # measured 20 s


def test_the_four_tess_curves_give_the_period_of_the_paper(wasp43):
    de = archive_run(WASP43, wasp43)
    assert de.ok and de.fit.kept.all() and len(de.rows) == 4
    gap = de.fit.P - PAPER_43_P[0]
    assert abs(gap) < 3 * np.hypot(de.fit.P_error, PAPER_43_P[1])     # measured 0.8 sigma
    assert 5e-8 < de.fit.P_error < 3e-7


def test_the_real_all_missions_curves_give_the_period_the_failed_fit_missed(all_missions):
    """The fit of ADR 0014 started from the archive period 4.23452 (sigma 1.5e-5), with the
    archive epoch 760 epochs before the data, and ended at 4.234509 with its folded curves
    hundreds of seconds out of phase. The data ephemeris from the same input curves (split and
    normalised, not detrended), the HST visits left out, gives the ground-only period."""
    de = archive_run(HATP26, all_missions)
    assert de.ok, de.reason
    assert int(de.fit.kept.sum()) == 8                              # of the 17 non-HST curves
    notes = {r['label']: r['note'] for r in de.rows}
    assert notes['t0_f8_e16.csv'] == notes['t0_f8_e17.csv'] == 'not timed (systematics model)'
    assert abs(de.fit.P - PAPER_26_P[0]) < 3 * np.hypot(de.fit.P_error, PAPER_26_P[1])
    assert abs(de.fit.P - HATP26['P']) > 1 * HATP26['sigma_P']      # the archive is 1.4 sigma off
    assert de.fit.P_error < HATP26['sigma_P']                       # and the data are tighter
    niriss = next(r for r in de.rows if r['label'] == 't0_f1_e18.csv')
    assert niriss['error'] * 86400 < 120                            # measured 48 s


def test_the_period_does_not_depend_on_the_assumed_shape(wasp43, all_missions):
    """Only the timing is fitted, so the shape the archive gives should do as well as a good
    one: the periods agree within one sigma."""
    for planet, curves, good in ((WASP43, wasp43, (0.1573, 4.86, 82.25)),
                                 (HATP26, all_missions, (0.0737, 12.0, 88.0))):
        a, b = archive_run(planet, curves), archive_run(planet, curves, good)
        assert a.ok and b.ok
        assert abs(a.fit.P - b.fit.P) < max(a.fit.P_error, b.fit.P_error)


def test_the_curves_that_do_not_cover_the_transit_are_named_with_a_reason(all_missions):
    de = archive_run(HATP26, all_missions)
    reasons = {r['note'] for r in de.rows if not r['kept']}
    assert {'does not reach both sides of the transit', 'only 27 points',
            'not timed (systematics model)'} <= reasons
    assert any(r.startswith('no transit is detected') for r in reasons)


def test_the_two_real_jwst_visits_are_too_few_to_give_a_period():
    curves = curves_of('wasp39b_jwst', '*.csv')
    de = data_ephemeris(curves, 2455342.96913, 4.0552941, 168., 0.145, 11.4, 87.8)
    assert not de.ok and 'at least 3 are needed' in de.reason
    assert 1 <= len({r['epoch'] for r in de.rows if r['epoch'] is not None}) <= 2


# ---- synthetic curves with a known answer ---------------------------------------------

P_TRUE, T0_TRUE, T14 = 2.5, 2455000.0, 120.


def synthetic(epochs, shift=None, noise=3e-4, rng=None, points=400, rp=0.1, span=0.12):
    rng = rng or np.random.default_rng(1)
    shape = transit_shape(P_TRUE, rp, 8.0, 88.0)
    out = []
    for k, n in enumerate(epochs):
        centre = T0_TRUE + n * P_TRUE + (0. if shift is None else shift.get(n, 0.))
        t = centre + np.linspace(-span, span, points)
        shape.t0 = centre
        flux = batman.TransitModel(shape, t).light_curve(shape) * (1 + 0.002 * (t - centre))
        out.append((f'c{n}', t, flux + rng.normal(0, noise, len(t)), np.full(len(t), noise), True))
    return out


def test_the_known_period_is_recovered_from_a_wrong_archive_period():
    epochs = [0, 7, 40, 90, 150]
    # the archive period is 1e-4 off: 150 epochs drift 0.015 d (22 minutes), inside the scan
    de = data_ephemeris(synthetic(epochs), T0_TRUE, P_TRUE + 1e-4, T14, 0.1, 8.0, 88.0)
    assert de.ok, de.reason
    assert abs(de.fit.P - P_TRUE) < 3 * de.fit.P_error and de.fit.P_error < 1e-5
    # T0 is the time at the reference epoch
    assert abs(de.fit.T0 - (T0_TRUE + de.fit.ref_epoch * P_TRUE)) < 3 * de.fit.T0_error + 1e-4


def test_a_period_error_that_moves_a_transit_out_of_the_scan_gives_no_ephemeris():
    # 150 epochs x 1e-3 d = 0.15 d: more than the transit duration, so the far curves are lost
    # (the curves are wide enough to reach both sides of the transit where the archive puts it)
    de = data_ephemeris(synthetic([0, 7, 40, 90, 150], span=0.4, points=1200), T0_TRUE,
                        P_TRUE + 1e-3, T14, 0.1, 8.0, 88.0)
    notes = [r['note'] for r in de.rows]
    assert 'the transit is not inside the scan around the expected time' in notes
    assert [r['epoch'] for r in de.rows if r['time'] is not None] == [0, 7, 40]
    # the three nearest curves are timed (epochs 0, 7, 40), so there are enough epochs and the
    # period is found from them; the far two are reported
    assert de.ok and int(de.fit.kept.sum()) == 3


def test_a_curve_with_no_transit_is_not_timed():
    flat = synthetic([0, 7, 40], rp=0.0001)
    fit = fit_midtime(flat[0][1], flat[0][2], flat[0][3], T0_TRUE, T14, P_TRUE, 0.1, 8.0, 88.0)
    assert isinstance(fit, str) and 'no transit is detected' in fit


def test_one_curve_far_from_the_line_is_dropped_and_named():
    epochs = [0, 7, 40, 90, 150, 200]
    de = data_ephemeris(synthetic(epochs, shift={90: 0.03}), T0_TRUE, P_TRUE, T14, 0.1, 8.0, 88.0)
    assert de.ok, de.reason
    kept = {r['label']: r['kept'] for r in de.rows}
    assert kept['c90'] is False and sum(kept.values()) == 5     # the other five stay
    assert abs(de.fit.P - P_TRUE) < 3 * de.fit.P_error
    assert [r['note'] for r in de.rows if r['label'] == 'c90'] == ['dropped: far from the line']


def test_wrongly_rounded_epochs_are_refused_not_fitted():
    # three curves 1.3 periods apart from the archive's view: residuals of a day or more
    times = np.array([2455000.0, 2455001.2, 2455002.0])
    fit, why = linear_ephemeris([0, 1, 2], times, np.full(3, 1e-3), T14)
    assert fit is None and 'larger than half the transit duration' in why    # none is clipped


def test_a_few_distinct_epochs_are_needed_after_clipping_too():
    fit, why = linear_ephemeris([0, 0, 5, 5], [0., 0., 12.5, 12.5], [1e-4] * 4, T14)
    assert fit is None and f'fewer than {MIN_EPOCHS}' in why


def test_red_noise_widens_the_error():
    rng = np.random.default_rng(2)
    shape = transit_shape(P_TRUE, 0.1, 8.0, 88.0)
    t = T0_TRUE + np.linspace(-0.12, 0.12, 600)
    shape.t0 = T0_TRUE
    clean = batman.TransitModel(shape, t).light_curve(shape)
    white = clean + rng.normal(0, 3e-4, len(t))
    # correlated noise of the same size: a slow wave
    red = clean + 3e-4 * 2 * np.sin(2 * np.pi * (t - t[0]) / 0.07) + rng.normal(0, 1e-4, len(t))
    args = (T0_TRUE, T14, P_TRUE, 0.1, 8.0, 88.0)
    a = fit_midtime(t, white, np.full(len(t), 3e-4), *args)
    b = fit_midtime(t, red, np.full(len(t), 1e-4), *args)
    assert a.beta < 1.4 and b.beta > 1.5
    # the error is scaled by beta: a wave of this size must cost an error about beta times larger
    # than the same data read as white (the beta-free chi-squared curvature)
    assert b.error > 1.4 * (b.error / max(b.beta, b.chi2r ** 0.5, 1.))


def test_the_coverage_rules():
    t = np.linspace(-0.2, 0.2, 200)
    assert covers_the_transit(t, 0., T14) == (True, '')
    assert covers_the_transit(t[:20], 0., T14)[1] == 'only 20 points'
    assert 'both sides' in covers_the_transit(t[t < 0.04], 0., T14)[1]
    assert 'in the transit' in covers_the_transit(np.r_[t[t < -0.07], t[t > 0.07]], 0., T14)[1]


def test_the_result_type_says_why_when_it_is_not_ok():
    assert DataEphemeris(False, 'x').fit is None


def test_scatter_beyond_the_errors_scales_the_error_of_the_period_up():
    rng = np.random.default_rng(4)
    epochs = np.arange(0, 100, 8)
    err = np.full(len(epochs), 1e-4)
    exact = T0_TRUE + epochs * P_TRUE
    tight, _ = linear_ephemeris(epochs, exact + rng.normal(0, 1e-4, len(epochs)), err, T14)
    loose, _ = linear_ephemeris(epochs, exact + rng.normal(0, 5e-4, len(epochs)), err, T14)
    assert tight.scale < 1.6 and loose.scale > 3
    assert loose.P_error > 2.5 * tight.P_error                    # about five times


# ---- in the pipeline: Retrieval.centre_ephemeris ---------------------------------------

def pipeline(monkeypatch, tmp_path, planet, folder, pattern, mission, hst_filter=None, **config):
    """A run with the archive's values for `planet` and the real curves in `folder`."""
    from types import SimpleNamespace

    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    run = Retrieval('x', FitConfig(mission=mission, **config))
    run.t0, run.P, run.t14, run.host_r = planet['t0'], planet['P'], planet['t14'], (planet['host_r'], 0.05)

    def constrain(pr):                                     # the archive's width, as the real one sets it
        pr.loc[pr['Parameter'] == 'P', ['Distribution', 'Input_B']] = ['gaussian', planet['sigma_P']]
        return planet['sigma_P']
    monkeypatch.setattr(run, '_constrain_period', constrain)
    paths = sorted((FIX / folder).glob(pattern), key=lambda p: [int(x) for x in
                                                                __import__('re').findall(r'\d+', p.name)])
    meta = {}
    if hst_filter is not None:
        # a mission with timed = False (ADR 0032) marks its curves, whatever model they use
        meta = {str(p): {'detrending': 1, 'timed': False} for p in paths if p.name.startswith(hst_filter)}
    curves = SimpleNamespace(paths=[str(p) for p in paths], meta=meta)
    pr = pd.DataFrame([['P', 'gaussian', planet['P'], planet['sigma_P'], ''],
                       ['t0', 'gaussian', planet['t0'], 7e-3, ''],
                       ['a', 'gaussian', *planet['priors'].iloc[0, [1, 2]], ''],
                       ['inc', 'gaussian', *planet['priors'].iloc[1, [1, 2]], ''],
                       ['rp', 'uniform', *planet['priors'].iloc[2, [1, 2]], 0]],
                      columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter'])
    return run, curves, pr


def prior(pr, name, column):
    return float(pr.loc[pr['Parameter'] == name, column].iloc[0])


def test_the_priors_are_centred_on_the_data_ephemeris_of_the_real_all_missions_curves(
        monkeypatch, tmp_path, capsys):
    run, curves, pr = pipeline(monkeypatch, tmp_path, HATP26, 'hatp26b_all_missions',
                               't0_f*_e*.csv', ['tess', 'jwst', 'external'], hst_filter='t0_f8')
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'Ephemeris from the data (8 of 19 curves)' in out and 'Priors on P and t0 centred on the ephemeris from the data' in out
    assert abs(prior(pr, 'P', 'Input_A') - 4.2345016) < 5e-7
    assert 5e-6 < prior(pr, 'P', 'Input_B') < 2e-5               # five times the data error
    # the t0 prior is at a transit time of the data ephemeris, not 760 epochs before the data
    assert abs(prior(pr, 't0', 'Input_A') - 2459623.84454) < 1e-3
    assert prior(pr, 't0', 'Input_B') < 7e-3
    # the period gap to the archive is 1.2 sigma: no warning about disagreement
    assert 'differ by' not in out


def test_switching_it_off_keeps_the_archive_priors(monkeypatch, tmp_path, capsys):
    run, curves, pr = pipeline(monkeypatch, tmp_path, HATP26, 'hatp26b_all_missions',
                               't0_f*_e*.csv', ['tess', 'jwst', 'external'], hst_filter='t0_f8',
                               data_ephemeris=False)
    pr = run.centre_ephemeris(pr, curves)
    out = capsys.readouterr().out
    assert prior(pr, 'P', 'Input_A') == HATP26['P'] and 'Data ephemeris' not in out


def test_wfc3_curves_are_not_timed_in_the_pipeline(monkeypatch, tmp_path, capsys):
    run, curves, pr = pipeline(monkeypatch, tmp_path, HATP26, 'hatp26b_all_missions',
                               't0_f*_e*.csv', ['tess', 'jwst', 'external'], hst_filter='t0_f8')
    run.measure_ephemeris(pr, curves)
    # 19 curves, 2 HST: the same 8 are kept whether or not the HST curves are there
    run2, curves2, pr2 = pipeline(monkeypatch, tmp_path, HATP26, 'hatp26b_all_missions',
                                  't0_f[0-7]_e*.csv', ['tess', 'jwst', 'external'])
    a, b = run.measure_ephemeris(pr, curves), run2.measure_ephemeris(pr2, curves2)
    assert a.fit.P == b.fit.P


def test_an_archive_period_that_the_data_contradict_is_reported_and_replaced(
        monkeypatch, tmp_path, capsys):
    wrong = dict(HATP26, P=4.23452 + 1e-4)       # 1e-4 d is 6 sigma of the archive's 1.5e-5
    run, curves, pr = pipeline(monkeypatch, tmp_path, wrong, 'hatp26b_all_missions',
                               't0_f*_e*.csv', ['tess', 'jwst', 'external'], hst_filter='t0_f8')
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'the period measured from the data differs from that of the archive by' in out
    # the far curves are 0.07 d from where the wrong period puts them, yet the period found is the
    # right one to within 1.3 of its own sigma (2.2e-6)
    assert abs(prior(pr, 'P', 'Input_A') - 4.2345016) < 3 * 2.5e-6


def test_the_tess_curves_alone_centre_the_priors_too(monkeypatch, tmp_path, capsys):
    run, curves, pr = pipeline(monkeypatch, tmp_path, WASP43, 'wasp43b_tess', 'transit_*.csv', 'tess')
    pr = run.centre_ephemeris(pr, curves)
    assert abs(prior(pr, 'P', 'Input_A') - PAPER_43_P[0]) < 3e-7
    assert prior(pr, 'P', 'Input_B') < 1e-6          # narrower than the archive's 1e-6


def test_a_period_the_data_cannot_improve_is_kept_but_widened_to_include_the_data(
        monkeypatch, tmp_path, capsys):
    tight = dict(WASP43, sigma_P=1e-9)             # an archive error far below what four curves give
    run, curves, pr = pipeline(monkeypatch, tmp_path, tight, 'wasp43b_tess', 'transit_*.csv', 'tess')
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'is no more precise than that of the archive' in out
    assert 'the period measured from the data differs from that of the archive by' in out      # 7.7 sigma
    assert 'Widened the prior on the period' in out
    assert prior(pr, 'P', 'Input_A') == WASP43['P']                         # the archive's centre
    # the data's period (0.81347415) is within about 2 sigma of the widened prior
    assert abs(prior(pr, 'P', 'Input_A') - 0.81347415) / prior(pr, 'P', 'Input_B') < 2.2
    assert prior(pr, 't0', 'Input_B') >= 3000 * prior(pr, 'P', 'Input_B') * 0.99     # covers the epochs


def test_bad_values_in_a_curve_do_not_stop_the_data_ephemeris(wasp43):
    nan = np.full(5, np.nan)
    broken = [(n, t.copy(), f.copy(), e.copy(), u) for n, t, f, e, u in wasp43]
    broken[0][2][:5] = nan                      # NaN flux
    broken[1][3][:5] = 0.                       # zero errors: infinite weights
    de = archive_run(WASP43, broken)
    assert de.ok and np.isfinite(de.fit.P) and de.fit.kept.all()


def test_a_failure_inside_the_new_step_falls_back_to_the_archive_priors(
        monkeypatch, tmp_path, capsys):
    import firefly.retrieval as retrieval
    run, curves, pr = pipeline(monkeypatch, tmp_path, WASP43, 'wasp43b_tess', 'transit_*.csv', 'tess')

    def explode(*args, **kwargs):
        raise np.linalg.LinAlgError('singular matrix')
    monkeypatch.setattr(retrieval.ephemeris, 'data_ephemeris', explode)
    pr = run.centre_ephemeris(pr, curves)            # must not raise
    out = ' '.join(capsys.readouterr().out.split())
    assert 'No data ephemeris' in out and 'singular matrix' in out
    assert prior(pr, 'P', 'Input_A') == WASP43['P']


def test_a_fit_with_too_few_curves_says_why_and_keeps_the_archive(monkeypatch, tmp_path, capsys):
    wasp39 = dict(t0=2455342.96913, P=4.0552941, sigma_P=3.4e-6, t14=168., host_r=0.9,
                  priors=pd.DataFrame([['a', 0.0486], ['inc', 87.7], ['rp', 0.0725]],
                                      columns=['Parameter', 'Input_A']).assign(
                      Input_B=[0.0097, 17.5, 0.2175]))
    run, curves, pr = pipeline(monkeypatch, tmp_path, wasp39, 'wasp39b_jwst', '*.csv', 'jwst')
    pr = run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())
    assert 'No data ephemeris' in out and 'The archive values are used' in out
    assert prior(pr, 'P', 'Input_A') == 4.0552941
