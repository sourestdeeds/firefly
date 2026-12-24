"""ADR 0056: which of MAST's targets are a planet's host star, on every JWST time series and WFC3 G141 target near a host of the NASA archive (2026-12-22)."""
import os
import types

import numpy as np
import pandas as pd
import pytest

from firefly.missions.targets import EPOCH, NAMED, NEAR, Star, host_name, host_star, is_target_of, observations_of

FIX = os.path.join(os.path.dirname(__file__), 'fixtures', 'mast_targets')
TARGETS = pd.read_csv(os.path.join(FIX, 'targets.csv'))
HOSTS = pd.read_csv(os.path.join(FIX, 'hosts.csv')).fillna(0)
STARS = {r.host: Star(r.host, r.ra, r.dec, r.sy_pmra, r.sy_pmdec) for r in HOSTS.itertuples()}
OWN = pd.DataFrame({name: star.owns(TARGETS) for name, star in STARS.items()})


def by_name_before(target, host):
    '''The rule of 0.44.0: MAST's wildcard on the host's name, and no further digit.'''
    return target.strip().upper().startswith(host.upper()) and not target.strip()[len(host):][:1].isdigit()


def of(host):
    return set(TARGETS.target_name[OWN[host]])


def test_nothing_that_the_search_by_name_found_is_lost():
    before = [(target, host) for host in STARS for target in TARGETS.target_name.unique() if by_name_before(target, host)]
    assert len(before) == 140 and all(target in of(host) for target, host in before)


@pytest.mark.parametrize('telescope, share, by_name', [('jwst', 0.95, 103), ('hst', 0.80, 65)])
def test_most_targets_near_a_host_are_found(telescope, share, by_name):
    mine = TARGETS.telescope == telescope
    found = OWN.any(axis=1)[mine].groupby(TARGETS.target_name[mine]).any()
    assert found.mean() >= share and sum(any(by_name_before(t, h) for h in STARS) for t in found.index) == by_name


def test_a_target_belongs_to_one_system():
    shared = {frozenset(OWN.columns[row]) for row in OWN.to_numpy() if row.sum() > 1}
    assert shared == {frozenset(s) for s in (('TOI-216.01', 'TOI-216.02'), ('TOI-836.01', 'TOI-836'), ('GJ 229', 'GJ 229 A'), ('TOI-1410', 'TOI-1410.01'))}        # two names of one star
    assert 'ADS 16402A' not in of('HAT-P-1') and 'WASP-94A' not in of('WASP-94 B') and 'WASP-94A' in of('WASP-94 A')
    assert of('WASP-12') == {'WASP-12'}


@pytest.mark.parametrize('host, some', [
    ('HD 209458', {'HD-209458', 'HD209458'}), ('WASP-76', {'BD+01-316', 'WASP-76'}), ('HAT-P-1', {'HATP1', 'HAT-1C'}),
    ('GJ 436', {'GJ-436', 'GJ-436-offset'}),                  # over an arcsec a year: 9.6 arcsec from the archive's position
    ('WASP-19', {'WASP-19CEN'}), ('WASP-6', {'WASP-6'})])     # HST scans, 27 and 12 arcsec off the star
def test_the_names_that_observers_use(host, some):
    assert some <= of(host)


@pytest.mark.parametrize('name, plain', [('HD 209458 b', 'HD 209458'), ('WASP-94 A b', 'WASP-94 A'), ('TRAPPIST-1 h', 'TRAPPIST-1'), ('TOI-216.01', 'TOI-216.01')])
def test_the_host_of_a_planet(name, plain):
    assert host_name(name) == plain


@pytest.mark.parametrize('target, host, same', [
    ('HD-209458', 'HD 209458', True), ('hd209458', 'HD 209458', True), ('LHS_3844', 'LHS 3844', True), ('WASP-121', 'WASP-12', False), ('HAT-P-12MAIN', 'HAT-P-1', False),
    ('HAT-P-12MAIN', 'HAT-P-12', True), ('HATP12', 'HAT-P-1', False), (np.nan, 'WASP-12', False), ('WASP-12', '', False)])
def test_names_are_compared_without_their_spelling(target, host, same):
    assert is_target_of(target, host) is same


def rows(*items):
    return pd.DataFrame(items, columns=['target_name', 's_ra', 's_dec', 't_min'])


def test_the_star_is_where_its_motion_took_it():
    star = Star('X', 359.9999, 60., pmra=1000., pmdec=-500.)                 # beside 0 h, at declination 60
    mjd = 51544.5 + (EPOCH - 2000 + 10) * 365.25                             # ten years on: 10 arcsec east, 5 south
    ra, dec = (359.9999 + 10 / 3600 / 0.5) % 360, 60 - 5 / 3600
    assert float(star.separation(ra, dec, mjd)) == pytest.approx(0, abs=0.01)
    assert float(star.separation(359.9999, 60., mjd)) == pytest.approx(np.hypot(10, 5), abs=0.01)
    assert float(star.separation(359.9999, 60., np.nan)) == pytest.approx(0)      # no date: the archive's position


def test_the_two_distances_and_what_has_no_position():
    star = Star('WASP-12', 97.6, 29.)
    table = rows(*[(name, 97.6, 29. + sep / 3600, 57204.) for name, sep in
                   (('ELSE', NEAR - .1), ('ELSE', NEAR + .1), ('WASP-12', NAMED - .1), ('WASP-12', NAMED + .1), ('WASP-121', NEAR + .1))], ('WASP-12', np.nan, np.nan, 57204.), ('ELSE', np.nan, np.nan, 57204.))
    assert star.owns(table).tolist() == [True, False, True, False, False, True, False]
    assert Star('WASP-12').owns(table).tolist() == [False, False, True, True, False, True, False]        # the archive has no position: by name
    assert not Star('X', 1., 2.).owns(rows()).any()


class Mast:
    '''query_criteria that remembers what it was asked and gives `table`.'''
    def __init__(self, table):
        self.table, self.asked = table, None

    def __call__(self, **criteria):
        self.asked = criteria
        return types.SimpleNamespace(to_pandas=lambda: self.table)


def test_mast_is_asked_by_position_and_by_name_without_one():
    mast = Mast(rows(('OTHER', 97.7, 29., 57204.), ('BD+1', 97.6, 29., 57204.)))
    found = observations_of(Star('WASP-12', 97.6, 29.), mast, calib_level=3)
    assert mast.asked == dict(coordinates='97.6 29.0', radius='90.0 arcsec', calib_level=3) and found.target_name.tolist() == ['BD+1'] and list(found.index) == [0]
    mast = Mast(rows(('WASP-121', 1., 1., 57204.), ('WASP-12b', 1., 1., 57204.)))
    assert observations_of(Star('WASP-12'), mast).target_name.tolist() == ['WASP-12b'] and mast.asked == dict(target_name='WASP-12*')
    assert observations_of(Star('X', 1., 1.), Mast(pd.DataFrame())).empty


def test_the_star_comes_from_the_archive_with_or_without_its_motion(monkeypatch):
    from firefly.prior import archive
    table = pd.DataFrame(dict(pl_name=['A b', 'B b', 'C b'], ra=[1., 2., np.nan], dec=[3., 4., np.nan], sy_pmra=[5., np.nan, 1.], sy_pmdec=[6., np.nan, 1.]))
    monkeypatch.setattr(archive.catalog, 'nasa', table)
    assert host_star('A b') == Star('A', 1., 3., 5., 6.) and host_star('B b') == Star('B', 2., 4., 0., 0.)
    assert host_star('C b') == Star('C') and not host_star('C b').placed and host_star('unknown b') == Star('unknown')
    monkeypatch.setattr(archive.catalog, 'nasa', table.drop(columns=['sy_pmra', 'sy_pmdec']))           # a table downloaded by an older version
    assert host_star('A b') == Star('A', 1., 3., 0., 0.)
    assert 'sy_pmra' in archive.NASA_URL and 'sy_pmdec' in archive.NASA_URL


def test_the_jwst_search_uses_it(monkeypatch):
    from firefly.missions import jwst
    table = rows(('HD-209458', 330.795, 18.884, 60000.), ('HD-1', 331., 18.884, 60000.)).assign(obs_id=['b', 'a'], instrument_name='N', filters='F', t_exptime=1., t_obs_release=[60001., 60001.], proposal_id='1')
    mast = Mast(table)
    monkeypatch.setattr(jwst, 'host_star', lambda name: Star(host_name(name), 330.795, 18.884))
    monkeypatch.setattr(jwst.obs, 'query_criteria', mast)
    found = jwst.jwst_search('HD 209458 b')
    assert found.target_name.tolist() == ['HD-209458'] and found.public.all() and mast.asked['obs_collection'] == 'JWST' and mast.asked['calib_level'] == 3


def test_an_archive_that_fails_for_a_moment_is_asked_again(monkeypatch, capsys):
    """MAST answered one of two searches of WASP-39 b with "Request failed" on 2026-12-24, and the fit ended there."""
    from firefly.utils import retry
    waits = []
    monkeypatch.setattr(retry.time, 'sleep', waits.append)
    mast, fails = Mast(rows(('BD+1', 97.6, 29., 57204.))), [2]

    def flaky(**criteria):
        if fails[0]:
            fails[0] -= 1
            raise RuntimeError('Request failed.')
        return mast(**criteria)
    assert observations_of(Star('WASP-12', 97.6, 29.), flaky, calib_level=3).target_name.tolist() == ['BD+1']
    assert waits == [5, 10] and capsys.readouterr().out.splitlines() == [f'MAST query attempt {n}/3 failed: Request failed.' for n in (1, 2)]
    for star in (Star('WASP-12', 97.6, 29.), Star('WASP-12')):
        fails[0] = 3
        with pytest.raises(RuntimeError):
            observations_of(star, flaky)
        assert fails[0] == 0


def test_every_question_to_mast_for_jwst_and_hst_is_repeated():
    import inspect
    import re

    from firefly.missions import hst_reduction, jwst
    for module in (jwst, hst_reduction):
        source = inspect.getsource(module)
        assert not re.search(r'\b(query_criteria|get_product_list)\(', source) and 'asked(' in source
