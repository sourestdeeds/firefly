"""
The archive's eccentric orbit against the radial velocities (ADR 0071, step 3): `firefly.analysis.orbit_check` and `firefly(cross_check=True)`. No network: `velocities` is replaced.
"""
import math

import pytest

from firefly import retrieval
from firefly.analysis import orbit_check, verdict
from firefly.config import FitConfig
from firefly.radial import velocities as radial
from firefly.retrieval import MultiRetrieval
from firefly.utils.geometry import stretch

HATP2 = dict(ecc=.517, ecc_err=.0019, w=188., w_err=.6, g=float(stretch(.517, 188.)))            # the orbit of ADR 0066, NASA's


def seen(g, error=.005, orbit='eccentric'):
    return dict(orbit=orbit, a_circular_over_true=(g, error))


def test_the_factor_of_an_orbit_has_the_errors_of_its_e_and_omega():
    g, error = orbit_check.factor(HATP2)
    assert g == pytest.approx(1.084, abs=1e-3) and 0.003 < error < 0.012
    assert orbit_check.factor(dict(HATP2, ecc_err=0., w_err=0.))[1] == 0. and orbit_check.factor(dict(HATP2, w_err=6.))[1] > 5 * error
    assert orbit_check.factor(dict(HATP2, ecc_err=.05, w_err=0.))[1] > error


def test_both_the_share_and_the_errors_must_be_passed():
    assert orbit_check.disagree(1.08, .005, 1.20, .005) and orbit_check.disagree(1.20, .005, 1.08, .005)
    assert not orbit_check.disagree(1.08, .001, 1.10, .001) and not orbit_check.disagree(1.08, .05, 1.20, .005) and not orbit_check.disagree(1.08, .005, 1.20, .05)


def test_omega_turned_by_180_degrees_is_seen():
    """What some codes give (Householder and Weiss 2022, arXiv:2212.06966)."""
    for ecc, w in ((.517, 188.), (.677, 122.), (.314, 156.)):
        turned = dict(ecc=ecc, ecc_err=.005, w=w + 180, w_err=1., g=float(stretch(ecc, w + 180)))
        assert orbit_check.disagree(*orbit_check.compare(turned, seen(float(stretch(ecc, w)))))


def test_velocities_that_say_nothing_give_nothing():
    for found in (None, {}, seen(1.08, orbit='not judged'), seen(math.nan)):
        assert orbit_check.compare(HATP2, found) is None


def run(monkeypatch, result, orbit=HATP2, **settings):
    """(what the run made of it, how often velocities() was asked)."""
    asked = []

    def ask(planet):
        asked.append(planet)
        if isinstance(result, Exception):
            raise result
        return result
    monkeypatch.setattr(radial, 'velocities', ask)
    monkeypatch.setattr(retrieval, 'ORBITS_SEEN', {})
    config = FitConfig(**settings)
    config.resolve()
    r = MultiRetrieval('HAT-P-2 b', config)
    r.orbit = orbit
    return r.check_orbit(), r.check_orbit(), asked


@pytest.mark.parametrize('g, words', [(1.09, 'The eccentricity in the archive agrees with the radial velocities (a factor of 1.084'), (1.25, 'Warning: the eccentricity in the archive changes a/R* by a factor of 1.084')])
def test_a_run_says_what_the_velocities_make_of_it_and_asks_once(g, words, monkeypatch, capsys):
    first, again, asked = run(monkeypatch, seen(g), cross_check=True)
    out = ' '.join(capsys.readouterr().out.split())
    assert first == again and first[2] == g and asked == ['HAT-P-2 b'] and out.count(words) == 2 and ('Both may be based on the same data' in out) is (g == 1.09)


def test_nothing_is_asked_unless_it_was_wanted_and_the_result_is_converted(monkeypatch, capsys):
    assert run(monkeypatch, seen(1.25)) == (None, None, []) and capsys.readouterr().out == ''
    assert run(monkeypatch, seen(1.25), orbit=None, cross_check=True) == (None, None, []) and 'has no effect for this planet' in capsys.readouterr().out


@pytest.mark.parametrize('result, words', [(None, 'not sufficient to check'), (OSError('no server'), 'Unable to compare the eccentricity with the radial velocities (OSError: no server)')])
def test_a_failure_or_no_velocities_is_a_line_and_the_fit_goes_on(result, words, monkeypatch, capsys):
    assert run(monkeypatch, result, cross_check=True)[0] is None and words in ' '.join(capsys.readouterr().out.split())


def test_the_verdict_names_both_factors(tmp_path, monkeypatch):
    from test_verdict import run_on
    fit = run_on(tmp_path, monkeypatch, 'transit')
    for found, said in (((1.084, .006, 1.25, .01), True), ((1.084, .006, 1.09, .01), False), (None, False)):
        fit.orbit_check = found
        reasons = fit.show_verdict()['reasons']
        assert any('which give a factor of 1.250 rather than 1.084' in r for r in reasons) is said


def test_the_run_checks_the_orbit_after_the_priors_and_before_the_fit_and_the_option_is_a_bool():
    import inspect
    source = inspect.getsource(MultiRetrieval.run)
    assert source.index('self.load_priors(') < source.index('self.orbit_check = self.check_orbit()') < source.index('self.fit(')
    assert FitConfig().cross_check is False
    with pytest.raises(ValueError, match='cross_check'):
        FitConfig(cross_check='full').resolve()
    assert verdict.judge(dict(a=8., inc=87., radii=[(.1, .001)], b=.3, out_of_line=False))['grade'] == verdict.CLEAR
