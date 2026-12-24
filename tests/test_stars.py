"""
a/R* from the star (ADR 0071, step 2): `firefly.analysis.stars`, the note before the fit and the reason in the verdict.
"""
import math
from types import SimpleNamespace

import pandas as pd
import pytest

from firefly import retrieval
from firefly.analysis import stars, verdict


def table(name='X b', mass=1., radius=1., **errors):
    return pd.DataFrame([dict(pl_name=name, st_mass=mass, st_rad=radius, **errors)])


def test_the_sun_and_a_year_give_215_and_the_errors_have_their_floors():
    (names, value, error), = stars.ratios('X b', 365.25, {'NASA': table()})
    assert names == 'NASA' and value == pytest.approx(215.03, rel=1e-3) and error / value == pytest.approx(math.hypot(.05 / 3, .042), rel=1e-6)
    assert stars.ratios('X b', 365.25, {'NASA': table(st_masserr1=.3, st_raderr1=.1)})[0][2] / value == pytest.approx(math.hypot(.1, .1), rel=1e-6)
    assert stars.ratios('X b', 365.25, {'NASA': table(st_masserr1=.3, st_raderr1=.6)})[0][2] / value == pytest.approx(math.hypot(.1, .6), rel=1e-6)      # not capped
    assert stars.ratios('X b', 365.25, {'NASA': table(st_masserr1=math.nan, st_raderr1=math.nan)})[0][2] == pytest.approx(error)


def test_archives_that_agree_are_one_source_and_those_without_a_star_are_left_out():
    got = stars.ratios('X b', 3., {'NASA': table(), 'EU': table(radius=1.005), 'OEC': table(radius=1.1), 'ORG': None})
    assert [n for n, *_ in got] == ['NASA, EU', 'OEC']
    assert stars.ratios('X b', 3., {'NASA': table(mass=math.nan), 'EU': table('Y b'), 'OEC': table(radius=0.)}) == [] and stars.ratios('X b', math.nan, {'NASA': table()}) == []


def test_only_a_value_far_from_every_star_is_questioned():
    one, two = ('NASA', 10., .3), ('EU', 12., .3)
    assert stars.questioned(8.9, [one]) and stars.questioned(11.1, [one]) and not stars.questioned(9.1, [one])
    assert not stars.questioned(11.5, [one, two]) and not stars.questioned(13.1, [one, two]) and stars.questioned(13.3, [one, two]) and stars.questioned(8.9, [one, two])
    assert not stars.questioned(8.9, [('NASA', 10., .5)]) and not stars.questioned(8.9, [one], error=.5)             # within 3 errors
    assert not stars.questioned(1., []) and not stars.questioned(math.nan, [one])


SOUND = dict(a=8., inc=87., radii=[(.1, .001)], b=.3, out_of_line=False)


def test_the_verdict_gives_both_values_and_leaves_a_prior_from_the_star_alone():
    facts = dict(SOUND, a_orbit=2.8, a_error=.1, stars=[['NASA', 4.48, .2], ['EU, OEC', 4.61, .2]])
    found = verdict.judge(facts)
    assert found['grade'] == verdict.CAUTION and 'a/R* of 2.80 does not agree with the mass and radius of the star, which give 4.48 (NASA) and 4.61 (EU, OEC)' in found['reasons'][0]
    for change in (dict(star_prior=True), dict(a_orbit=4.3), dict(stars=[]), dict(a_error=1.)):
        assert not any('the star' in r for r in verdict.judge({**facts, **change})['reasons'])
    assert verdict.judge({**facts, 'a_error': math.nan})['grade'] == verdict.CAUTION


def finished(folder, a=8., q=(.3, .3), ecc=None):
    (folder / 'output_parameters').mkdir(parents=True)
    rows = [('P', '-', 3., 1e-6), ('a/r*', '-', a, .05), ('inc', '-', 88., .1), ('rp/r*', 0, .1, .001), ('q0', 0, q[0], .1), ('q1', 0, q[1], .1)] + ([('ecc', '-', ecc, 0.), ('w', '-', 90., 0.)] if ecc is not None else [])
    pd.DataFrame([dict(Parameter=p, Telescope='-', Filter=f, Epoch='-', Best=b, Error=e) for p, f, b, e in rows]).to_csv(folder / 'output_parameters' / 'Complete_results.csv', index=False)
    return str(folder)


def test_a_circular_fit_of_an_eccentric_planet_is_compared_as_the_orbit_it_stands_for(tmp_path):
    star, orbit = [('NASA', 8., .3)], dict(ecc=.3, w=90., g=1.36)
    circle, bent = finished(tmp_path / 'circle', a=8. * 1.36, ecc=0.), finished(tmp_path / 'bent', a=8., ecc=.3)
    assert verdict.gather(circle, stars=star, orbit=orbit)['a_orbit'] == pytest.approx(8.) and verdict.gather(bent, stars=star, orbit=orbit)['a_orbit'] == 8.
    assert verdict.gather(circle, stars=star)['a_orbit'] == pytest.approx(10.88) and 'a_orbit' not in verdict.gather(circle)
    assert not any('the star' in r for r in verdict.judge(verdict.gather(circle, stars=star, orbit=orbit))['reasons']) and any('the star' in r for r in verdict.judge(verdict.gather(circle, stars=star))['reasons'])


def test_limb_darkening_at_an_edge_is_recorded_and_no_reason(tmp_path):
    for name, q, edge in (('mid', (.3, .3), False), ('low', (.01, .3), True), ('high', (.3, .99), True)):
        facts = verdict.gather(finished(tmp_path / name, q=q))
        assert facts['limb_edge'] is edge and verdict.judge(facts)['grade'] == verdict.CLEAR


def reader(given, tables, archive='nasa', monkeypatch=None):
    monkeypatch.setattr(retrieval.archives, 'catalog', SimpleNamespace(nasa=tables[0], eu=tables[1], oec=tables[2]))
    return SimpleNamespace(exoplanet='X b', P=(365.25, 1e-3), archive=archive, archive_values={'a/R*': (given, None)} if given else {})


@pytest.mark.parametrize('given, says', [(215., False), (150., True), (None, False)])
def test_a_run_says_when_the_archives_own_value_is_far_from_the_star(given, says, monkeypatch, capsys):
    run = reader(given, (table(), table(radius=1.03), None), monkeypatch=monkeypatch)
    got = retrieval.Retrieval.read_stars(run)
    out = ' '.join(capsys.readouterr().out.split())
    assert [n for n, *_ in got] == ['NASA', 'EU'] and ('The archive gives an a/R* of 150.00, whereas the mass and radius of the star give 215.03 (NASA) and 208.77 (EU)' in out) is says and (says or out == '')


def test_a_star_that_cannot_be_read_never_stops_a_run(monkeypatch, capsys):
    run = reader(215., (pd.DataFrame([dict(wrong=1)]), None, None), monkeypatch=monkeypatch)
    assert retrieval.Retrieval.read_stars(run) == [] and 'Unable to compare a/R* with the star (KeyError' in ' '.join(capsys.readouterr().out.split())


def test_the_error_of_archives_that_agree_is_the_larger_one():
    for first, second in ((.05, .2), (.2, .05)):
        (_, value, error), = stars.ratios('X b', 3., {'NASA': table(st_raderr1=first), 'EU': table(st_raderr1=second)})
        assert error / value == pytest.approx(math.hypot(.05 / 3, .2), rel=1e-6)


@pytest.mark.parametrize('value, questioned', [(4.95, False), (9., True)])
def test_the_verdict_of_a_real_run_has_the_stars_that_were_read(value, questioned, tmp_path, monkeypatch, capsys):
    """The saved fit of KELT-11 b (a/R* 4.95) against its star, and against one that it cannot belong to."""
    from test_verdict import run_on
    run = run_on(tmp_path, monkeypatch, 'transit')
    run.stars = [('NASA', value, .2)]
    found = run.show_verdict()
    assert any('does not agree with the mass and radius of the star' in r for r in found['reasons']) is questioned and found['facts']['stars'] == [['NASA', value, .2]]
    assert ('which give 9.00 (NASA)' in ' '.join(capsys.readouterr().out.split())) is questioned


def test_a_run_reads_the_stars_after_its_priors_and_before_the_fit():
    import inspect
    source = inspect.getsource(retrieval.MultiRetrieval.run)
    assert source.index('self.load_priors(') < source.index('self.stars = self.read_stars()') < source.index('self.fit(')
