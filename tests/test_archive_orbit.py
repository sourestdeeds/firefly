"""The result of a TESS-only fit is converted to the archive's eccentric orbit where that is measured, is no tide and matters (ADR 0066), on real NASA rows (tests/fixtures/nasa_orbit_rows.csv)."""
import math
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import least_squares
from test_eccentricity import assert_circular, build
from test_posterior import leave, valley

from firefly.analysis import posterior
from firefly.analysis.ephemeris import shape_from_priors, transit_shape
from firefly.analysis.preflight import contacts
from firefly.plotting.system import read_fit
from firefly.results import FitResults
from firefly.utils.constants import AU, R_SUN
from firefly.utils.geometry import circular_twin, eccentric_twin, impact_parameter, stretch

ROWS = pd.read_csv(Path(__file__).parent / 'fixtures' / 'nasa_orbit_rows.csv')
HELD = {'HAT-P-2 b': (0.5172, 188.01, 1.084), 'HD 17156 b': (0.6772, 122.06, 2.139), 'HD 118203 b': (0.3136, 155.5, 1.190), 'K2-25 b': (0.428, 120.0, 1.517)}
CIRCLES = ['WASP-12 b', 'WASP-121 b', 'WASP-19 b', 'WASP-4 b', 'WASP-18 b', '55 Cnc e', 'WASP-43 b', 'HD 3167 b', 'KELT-11 b', 'WASP-127 b', 'HAT-P-26 b', 'TrES-2 b', 'WASP-39 b', 'GJ 436 b', 'WASP-8 b']


@pytest.mark.parametrize('name', HELD)
def test_a_measured_eccentricity_that_matters_is_used_and_a_circle_is_fitted(name):
    e, w, g = HELD[name]
    b, p = build(name, None, rows=ROWS, transit_only=True)
    plain = build(name, False, rows=ROWS, transit_only=True)[1]
    assert_circular(p)
    assert (b.orbit['ecc'], b.orbit['w'], b.orbit['g']) == (e, w, pytest.approx(g, abs=1e-3))
    assert p['a'][1] == pytest.approx(g * plain['a'][1], rel=1e-3) and p['a'][2] / p['a'][1] == pytest.approx(plain['a'][2] / plain['a'][1])
    star = b.host_r[0] * R_SUN / AU
    assert impact_parameter(p['a'][1] / star, p['inc'][1]) == pytest.approx(impact_parameter(plain['a'][1] / star, plain['inc'][1], e, w), abs=1e-6)          # the same b
    assert {k: v for k, v in p.items() if k not in ('a', 'inc')}.__repr__() == {k: v for k, v in plain.items() if k not in ('a', 'inc')}.__repr__()
    assert f"with the archive values of e = {e:.3g}" in b.ecc_note and f'{g - 1:.0%} too large' in b.ecc_note and 'To keep the circular orbit, use fit_eccentricity=False' in b.ecc_note
    assert b.archive_values()['a/R*'][0] == pytest.approx(plain['a'][1] / star)                             # the Results block compares with the archive's own


@pytest.mark.parametrize('name', CIRCLES)
def test_the_others_stay_circular_with_the_priors_they_had(name):
    b, p = build(name, None, rows=ROWS, transit_only=True)
    assert_circular(p)
    assert b.orbit is None
    before = build(name, False, rows=ROWS, transit_only=True)[1]
    assert str(p) == str(before)


@pytest.mark.parametrize('name, words', [('WASP-12 b', 'looks like a tide on the star'), ('WASP-121 b', 'would only change a/R* by 0.9%'), ('WASP-19 b', 'no significant value'), ('WASP-8 b', 'no significant value')])
def test_a_circle_says_which_condition_made_it(name, words):
    assert words in build(name, None, rows=ROWS, transit_only=True)[0].ecc_note


@pytest.mark.parametrize('change, held', [
    (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=295.), False), (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=305.), True),
    (dict(pl_orbeccen=0.11, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=270.), True), (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=-85.), False),
    (dict(pl_orbeccen=0.031, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=90.), True), (dict(pl_orbeccen=0.029, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=90.), False),
    (dict(pl_orbeccenerr1=0.2, pl_orbeccenerr2=-0.2), True), (dict(pl_orbeccenerr1=0.212, pl_orbeccenerr2=-0.212), False), (dict(pl_orbeccenlim=1), False), (dict(pl_orblper=np.nan), False)])
def test_the_edges_of_each_condition(change, held):
    b, p = build('HAT-P-2 b', None, rows=ROWS.assign(**change), transit_only=True)
    assert_circular(p)
    assert (b.orbit is not None) is held


def test_other_fits_and_other_answers_are_as_they_were():
    assert build('HAT-P-2 b', None, rows=ROWS)[1]['ecc'][0] == 'gaussian'                               # with JWST or other data: ADR 0020
    assert build('HAT-P-2 b', True, rows=ROWS, transit_only=True)[1]['ecc'][0] == 'gaussian'
    assert_circular(build('HAT-P-2 b', False, rows=ROWS, transit_only=True)[1])
    b, p = build('HAT-P-2 b', None, archive='eu', rows=ROWS, transit_only=True)                         # only NASA's error is known to belong to the value
    assert_circular(p)


def test_a_priors_file_that_exists_is_not_converted(tmp_path, monkeypatch):
    """Its priors are not known to be those of the circular twin."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'firefly' / 'HAT-P-2 b').mkdir(parents=True)
    first, _ = build('HAT-P-2 b', None, rows=ROWS, save=True, transit_only=True)
    again, _ = build('HAT-P-2 b', None, rows=ROWS, save=True, transit_only=True)
    assert first.orbit and again.orbit is None and 'already exists' in again.ecc_note


def transit(name):
    '''batman's parameters of the planet's eccentric orbit as the archive has it, and the builder and priors table of its fit.'''
    b, p = build(name, None, rows=ROWS, transit_only=True)
    s = batman.TransitParams()
    s.t0, s.per, s.rp, s.a, s.inc = 0., b.P, (p['rp'][1] + p['rp'][2]) / 2, b.a * AU / (b.host_r[0] * R_SUN), b.inc
    s.ecc, s.w, s.u, s.limb_dark = b.orbit['ecc'], b.orbit['w'], [0.3, 0.2], 'quadratic'
    return b, s, pd.DataFrame([dict(Parameter=n, Input_A=v[1], Input_B=v[2]) for n, v in p.items()])


@pytest.mark.parametrize('name', HELD)
def test_the_checks_before_the_fit_see_the_transit_of_the_eccentric_orbit(name):
    b, s, table = transit(name)
    t = np.linspace(-0.3, 0.3, 60001)
    inside = t[batman.TransitModel(s, t).light_curve(s) < 1]
    k, a, inc = shape_from_priors(table, b.host_r[0])
    assert contacts(transit_shape(b.P, k, a, inc)) == pytest.approx((inside[-1] - inside[0]) * 1440, rel=0.02)
    free = pd.concat([table[~table.Parameter.isin(['a', 'inc', 'ecc', 'w'])], pd.DataFrame([dict(Parameter=n, Input_A=v, Input_B=0.) for n, v in (('a', b.a), ('inc', b.inc), ('ecc', s.ecc), ('w', s.w))])])
    assert shape_from_priors(free, b.host_r[0]) == pytest.approx((k, a, inc))                                   # a fit with other data, whose priors hold the eccentric orbit


def test_a_circular_shape_is_untouched():
    b, p = build('WASP-43 b', None, rows=ROWS, transit_only=True)
    table = pd.DataFrame([dict(Parameter=n, Input_A=v[1], Input_B=v[2]) for n, v in p.items()])
    k, a, inc = shape_from_priors(table, b.host_r[0])
    assert inc == b.inc and a == float(p['a'][1]) * AU / (b.host_r[0] * R_SUN)


@pytest.mark.parametrize('name', HELD)
def test_a_circle_fitted_to_the_eccentric_transit_converts_to_what_was_put_in(name):
    """Criterion V2: noiseless transits of b 0.3."""
    _, s, _ = transit(name)
    a, k, e, w = s.a, s.rp, s.ecc, s.w
    s.inc = inc = math.degrees(math.acos(0.3 / impact_parameter(a, 0., e, w)))
    t = np.linspace(-0.25, 0.25, 4001)
    truth = batman.TransitModel(s, t, max_err=0.1).light_curve(s)
    s.ecc, s.w = 0., 90.
    start = circular_twin(a, inc, e, w)[0]

    def off(x):
        s.a, s.rp, s.inc = x[0] * start, x[2] * k, math.degrees(math.acos(min(abs(x[1]) / (x[0] * start), 1.)))
        return (batman.TransitModel(s, t - x[3] / 100, max_err=0.1).light_curve(s) - truth) * 1e6
    off(least_squares(off, [1.05, 0.35, 1., 0.], diff_step=1e-4, x_scale=[0.05, 0.1, 0.01, 0.01]).x)
    found = eccentric_twin(s.a, s.inc, e, w)
    assert found[0] == pytest.approx(a, rel=0.015) and s.rp == pytest.approx(k, rel=0.003) and impact_parameter(*found, e, w) == pytest.approx(0.3, abs=0.05)
    assert not s.a == pytest.approx(a, rel=0.05)                                                               # the circle's own


ORBIT = dict(ecc=0.5172, ecc_err=0.0019, w=188.01, w_err=0.2, g=1.0836)


def test_the_two_twins_are_inverses_and_keep_b():
    a, inc = circular_twin(9.2, 87.1, 0.6772, 122.)
    assert eccentric_twin(a, inc, 0.6772, 122.) == pytest.approx((9.2, 87.1)) and impact_parameter(a, inc) == pytest.approx(impact_parameter(9.2, 87.1, 0.6772, 122.))
    assert circular_twin(9.2, 87.1, 0., 90.) == pytest.approx((9.2, 87.1)) and stretch(0.6772, 122.06) == pytest.approx(2.139, abs=1e-3)


def test_the_posterior_is_converted_and_the_run_reports_it(tmp_path):
    circle, folder = leave(tmp_path / 'c', valley()), leave(tmp_path / 'firefly' / 'X b' / 'output_parameters', valley())
    posterior.write_posterior(circle)
    posterior.write_posterior(folder, ORBIT)
    before, after = posterior.read_posterior(circle), posterior.read_posterior(folder)
    assert after['a/r*', '-'][0] == pytest.approx(before['a/r*', '-'][0] / stretch(ORBIT['ecc'], ORBIT['w'])) and after['b', '-'] == pytest.approx(before['b', '-']) and after['rp/r*', '0'] == before['rp/r*', '0']
    assert impact_parameter(after['a/r*', '-'][0], after['inc', '-'][0], ORBIT['ecc'], ORBIT['w']) == pytest.approx(before['b', '-'][0], abs=0.03)
    best = [pd.read_csv(f'{f}/posterior.csv').set_index('Parameter').Best for f in (circle, folder)]
    assert best[1]['a/r*'] == pytest.approx(best[0]['a/r*'] / stretch(ORBIT['ecc'], ORBIT['w'])) and best[1]['b'] == pytest.approx(best[0]['b'])
    kept = posterior.read_orbit(folder)
    assert kept['circle']['a/r*']['median'] == pytest.approx(before['a/r*', '-'][0]) and kept['ecc'] == ORBIT['ecc'] and posterior.read_orbit(circle) is None
    fitted, plain = FitResults(f'{folder}/Complete_results.csv'), FitResults(f'{circle}/Complete_results.csv')
    assert (fitted.ar, fitted.ecc, fitted.w, fitted.eccerr) == (after['a/r*', '-'][0], ORBIT['ecc'], ORBIT['w'], ORBIT['ecc_err']) and plain.ecc == 0
    assert fitted.a == pytest.approx(plain.a / stretch(ORBIT['ecc'], ORBIT['w']))
    info = read_fit('X b', 0, str(tmp_path / 'firefly'))
    assert (info.ecc, info.w, info.a, info.b) == (ORBIT['ecc'], ORBIT['w'], after['a/r*', '-'][0], after['b', '-'][0])


def test_the_errors_of_the_orbit_are_in_those_of_a_once_however_many_batches(tmp_path):
    wide = dict(ORBIT, ecc=0.3136, ecc_err=0.05, w=155.5, w_err=6.)
    sharp = dict(wide, ecc_err=0., w_err=0.)
    rng = np.random.default_rng(1)
    share = np.std(np.log(stretch(rng.normal(0.3136, 0.05, 100000), rng.normal(155.5, 6., 100000))))
    for n in (1, 3):
        batches = [valley(i) for i in range(n)]
        a = {}
        for word, orbit in (('wide', wide), ('sharp', sharp)):
            posterior.write_posterior(leave(tmp_path / f'{word}{n}', *batches), orbit)
            a[word] = posterior.read_posterior(tmp_path / f'{word}{n}')['a/r*', '-']
        assert a['wide'][0] == a['sharp'][0] and a['wide'][1] ** 2 - a['sharp'][1] ** 2 == pytest.approx((share * a['wide'][0]) ** 2, rel=0.15)


def test_an_orbit_the_user_wrote_in_the_priors_is_not_converted_again(tmp_path):
    folder = leave(tmp_path / 'o', valley(), ecc=0.3, w=40.)
    posterior.write_posterior(folder, ORBIT)
    plain = leave(tmp_path / 'p', valley(), ecc=0.3, w=40.)
    posterior.write_posterior(plain)
    assert posterior.read_posterior(folder) == posterior.read_posterior(plain) and posterior.read_orbit(folder) is None


def test_the_run_says_that_the_result_was_converted_or_that_it_was_not(tmp_path, capsys):
    from firefly.retrieval import MultiRetrieval
    for name, made in (('o', True), ('empty', False)):
        run = MultiRetrieval.__new__(MultiRetrieval)
        run.exo_folder, run.orbit = str(tmp_path / name), ORBIT
        where = tmp_path / name / 'output_parameters'
        leave(where, valley()) if made else where.mkdir(parents=True)
        if not isinstance(getattr(type(run), 'results_folder', None), property):
            run.results_folder = str(where)
        run.summarise_posterior()
        said = ' '.join(capsys.readouterr().out.split())
        assert ('have been converted from a circular orbit to that of the archive (e = 0.517, w = 188 degrees), which divides a/R* by 1.084' in said) is made and ('and assume a circular orbit.' in said) is not made


def test_the_orbit_reaches_the_run(monkeypatch, tmp_path):
    from firefly.retrieval import MultiRetrieval
    builder, _ = build('HAT-P-2 b', None, rows=ROWS, transit_only=True)
    summary = builder.build()
    monkeypatch.setattr('firefly.retrieval.priors', lambda *a, **k: ((6000, 1), (0, 1), (1, .1), (4, 1), 0., 1., 100., summary))
    run = MultiRetrieval.__new__(MultiRetrieval)
    from types import SimpleNamespace
    run.exoplanet, run.config = 'HAT-P-2 b', SimpleNamespace(fit_ttv=True, ephemeris_source='auto', inclination_prior='wide', a_prior_width=0.2)
    run.load_priors('nasa', None, transit_only=True)
    assert run.orbit is builder.orbit and run.orbit['g'] == pytest.approx(1.084, abs=1e-3)


def test_the_orbits_errors_are_added_to_those_of_the_fit_on_both_sides():
    """In quadrature: neither the fit's own error nor the orbit's may be lost, which a small one would hide."""
    from firefly.analysis.posterior import with_orbit_errors
    orbit = dict(ecc=0.517, ecc_err=0.02, w=188., w_err=2.)
    made = {}
    for size in (0., 0.3):
        found = {('a/r*', None): dict(median=9.2, lower=size, upper=2 * size), ('inc', None): dict(median=86.8, lower=size, upper=2 * size)}
        made[size] = with_orbit_errors(found, orbit)
    for key in made[0.]:
        for side, own in (('lower', 0.3), ('upper', 0.6)):
            assert made[0.][key][side] > 0 and made[0.3][key][side] == pytest.approx(np.hypot(own, made[0.][key][side]))
