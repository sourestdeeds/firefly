"""A TESS-only fit takes the archive's eccentricity where it is measured, is no tide and matters (ADR 0066), on real NASA rows (tests/fixtures/nasa_orbit_rows.csv)."""
import math
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import least_squares
from test_eccentricity import assert_circular, build

from firefly.analysis.ephemeris import shape_from_priors, transit_shape
from firefly.analysis.preflight import contacts
from firefly.utils.constants import AU, R_SUN

ROWS = pd.read_csv(Path(__file__).parent / 'fixtures' / 'nasa_orbit_rows.csv')
HELD = {'HAT-P-2 b': (0.5172, 188.01, 1.084), 'HD 17156 b': (0.6772, 122.06, 2.139), 'HD 118203 b': (0.3136, 155.5, 1.190), 'K2-25 b': (0.428, 120.0, 1.517)}
CIRCLES = ['WASP-12 b', 'WASP-121 b', 'WASP-19 b', 'WASP-4 b', 'WASP-18 b', '55 Cnc e', 'WASP-43 b', 'HD 3167 b', 'KELT-11 b', 'WASP-127 b', 'HAT-P-26 b', 'TrES-2 b', 'WASP-39 b', 'GJ 436 b', 'WASP-8 b']


@pytest.mark.parametrize('name', HELD)
def test_a_measured_eccentricity_that_matters_is_held(name):
    e, w, g = HELD[name]
    b, p = build(name, None, rows=ROWS, transit_only=True)
    assert p['ecc'] == ('fixed', e, '') and p['w'] == ('fixed', w, '')
    assert b.archive_orbit() == (pytest.approx(g, abs=1e-3), '')
    assert f"Orbit held at the archive's e = {e:.3g}" in b.ecc_note and f'{g - 1:.0%} too large (ADR 0066)' in b.ecc_note and 'fit_eccentricity=False gives a circle' in b.ecc_note


@pytest.mark.parametrize('name', CIRCLES)
def test_the_others_stay_circular_with_the_priors_they_had(name):
    b, p = build(name, None, rows=ROWS, transit_only=True)
    assert_circular(p)
    before = build(name, False, rows=ROWS, transit_only=True)[1]
    assert str(p) == str(before)


@pytest.mark.parametrize('name, words', [('WASP-12 b', 'looks like a tide on the star'), ('WASP-121 b', 'changes a/R* by only 0.9%'), ('WASP-19 b', 'no significant value'), ('WASP-8 b', 'no significant value')])
def test_a_circle_says_which_condition_made_it(name, words):
    assert words in build(name, None, rows=ROWS, transit_only=True)[0].ecc_note


@pytest.mark.parametrize('change, held', [
    (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=295.), False), (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=305.), True),
    (dict(pl_orbeccen=0.11, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=270.), True), (dict(pl_orbeccen=0.09, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=-85.), False),
    (dict(pl_orbeccen=0.031, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=90.), True), (dict(pl_orbeccen=0.029, pl_orbeccenerr1=0.001, pl_orbeccenerr2=-0.001, pl_orblper=90.), False),
    (dict(pl_orbeccenerr1=0.2, pl_orbeccenerr2=-0.2), True), (dict(pl_orbeccenerr1=0.212, pl_orbeccenerr2=-0.212), False), (dict(pl_orbeccenlim=1), False), (dict(pl_orblper=np.nan), False)])
def test_the_edges_of_each_condition(change, held):
    b, p = build('HAT-P-2 b', None, rows=ROWS.assign(**change), transit_only=True)
    assert (p['ecc'][1] > 0) is held and p['ecc'][0] == 'fixed'


def test_other_fits_and_other_answers_are_as_they_were():
    assert build('HAT-P-2 b', None, rows=ROWS)[1]['ecc'][0] == 'gaussian'                               # with JWST or other data: ADR 0020
    assert build('HAT-P-2 b', True, rows=ROWS, transit_only=True)[1]['ecc'][0] == 'gaussian'
    assert_circular(build('HAT-P-2 b', False, rows=ROWS, transit_only=True)[1])
    b, p = build('HAT-P-2 b', None, archive='eu', rows=ROWS, transit_only=True)                         # only NASA's error is known to belong to the value
    assert_circular(p)


def test_what_the_errors_of_the_orbit_add_is_that_of_drawn_orbits():
    b, _ = build('HD 118203 b', None, rows=ROWS, transit_only=True)
    rng = np.random.default_rng(1)
    e, w = rng.normal(b.ecc, b.ecc_err, 100000), np.radians(rng.normal(b.w, b.w_err, 100000))
    g = (1 + e * np.sin(w)) / np.sqrt(1 - e ** 2)
    said = float(b._orbit_error(1.).split('add ')[1].split('%')[0]) / 100
    assert said == pytest.approx(np.std(np.log(g)), abs=0.0008)


def orbit(name):
    '''batman's parameters of the planet as the archive has it, and the priors table of its fit.'''
    b, p = build(name, None, rows=ROWS, transit_only=True)
    a = float(p['a'][1]) * AU / (b.host_r[0] * R_SUN)
    s = batman.TransitParams()
    k = (p['rp'][1] + p['rp'][2]) / 2
    s.t0, s.per, s.rp, s.a, s.inc, s.ecc, s.w, s.u, s.limb_dark = 0., b.P, k, a, b.inc, b.ecc, b.w, [0.3, 0.2], 'quadratic'
    table = pd.DataFrame([dict(Parameter=n, Input_A=v[1], Input_B=v[2]) for n, v in p.items()])
    return b, s, table


@pytest.mark.parametrize('name', ['HAT-P-2 b', 'HD 17156 b', 'K2-25 b'])
def test_the_checks_before_the_fit_see_the_transit_of_the_eccentric_orbit(name):
    b, s, table = orbit(name)
    t = np.linspace(-0.3, 0.3, 60001)
    inside = t[batman.TransitModel(s, t).light_curve(s) < 1]
    shape = transit_shape(b.P, *shape_from_priors(table, b.host_r[0]))
    assert contacts(shape) == pytest.approx((inside[-1] - inside[0]) * 1440, rel=0.02)
    circle = transit_shape(b.P, s.rp, s.a, s.inc)
    assert not contacts(circle) == pytest.approx((inside[-1] - inside[0]) * 1440, rel=0.04)              # what they saw before


def test_a_circular_shape_is_untouched():
    b, _, table = orbit('WASP-43 b')
    k, a, inc = shape_from_priors(table, b.host_r[0])
    assert inc == b.inc and a == float(table.set_index('Parameter').loc['a', 'Input_A']) * AU / (b.host_r[0] * R_SUN)


@pytest.mark.parametrize('name', ['HAT-P-2 b', 'HD 17156 b', 'K2-25 b'])
def test_the_right_orbit_gives_back_a_and_a_circle_gives_g_times_it(name):
    """Criterion 2: noiseless transits, fitted with e and w held and as a circle."""
    b, s, _ = orbit(name)
    s.inc = math.degrees(math.acos(0.3 / (s.a * (1 - s.ecc ** 2) / (1 + s.ecc * math.sin(math.radians(s.w))))))        # b 0.3, so that a and i are both seen
    a, inc, k, e, w = s.a, s.inc, s.rp, s.ecc, s.w
    t = np.linspace(-0.25, 0.25, 4001)
    truth = batman.TransitModel(s, t, max_err=0.1).light_curve(s)

    def fit(ecc, omega, start):
        s.ecc, s.w = ecc, omega

        def off(x):
            s.a, impact, s.rp = x[0] * a, x[1], x[2] * k
            s.inc = math.degrees(math.acos(min(abs(impact) / (s.a * (1 - ecc ** 2) / (1 + ecc * math.sin(math.radians(omega)))), 1.)))
            return (batman.TransitModel(s, t, max_err=0.1).light_curve(s) - truth) * 1e6
        x = least_squares(off, [start, 0.35, 1.], diff_step=1e-4, x_scale=[0.05, 0.1, 0.01]).x
        off(x)
        return s.a, s.inc
    g = (1 + e * math.sin(math.radians(w))) / math.sqrt(1 - e ** 2)
    held = fit(e, w, 1.05)
    assert held[0] == pytest.approx(a, rel=0.005) and held[1] == pytest.approx(inc, abs=0.1)
    assert fit(0., 90., g * 1.05)[0] == pytest.approx(g * a, rel=0.02)


def test_the_fast_fit_of_a_circle_does_not_centre_the_priors_of_an_eccentric_orbit(tmp_path, capsys):
    from types import SimpleNamespace

    from firefly.retrieval import MultiRetrieval
    _, _, table = orbit('HAT-P-2 b')
    run = MultiRetrieval.__new__(MultiRetrieval)
    run.config, run.exo_folder, run.host_r, run.priors_csv = SimpleNamespace(prior_start='fit'), str(tmp_path), (1.39, 0.07), str(tmp_path / 'p.csv')
    table.to_csv(run.priors_csv, index=False)
    type(run).as_before, kept = True, type(run).as_before
    try:
        run.priors_locked = lambda: False
        assert run.start_from_fit(SimpleNamespace(paths=[])) is False
    finally:
        type(run).as_before = kept
    assert 'fits a circular orbit, and this one is eccentric' in ' '.join(capsys.readouterr().out.split())
