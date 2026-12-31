"""
velocities() (ADR 0067): the orbit fit, the sources and the traps that the public files hold. No network: downloads are replaced, and the archive's table is a small one made here. The files in fixtures/velocities are real.
"""
import json
import os
import signal
import subprocess
import sys

import batman
import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)

from firefly.prior import archive  # noqa: E402
from firefly.missions.targets import Star  # noqa: E402
from firefly.radial import orbit, sources  # noqa: E402
import firefly.radial.velocities  # noqa: E402
from firefly.radial.sources import VelocitySet  # noqa: E402

V = sys.modules['firefly.radial.velocities']
FIX = os.path.join(ROOT, 'tests', 'fixtures', 'velocities')
HD3167 = Star('HD 3167', 8.7397, 4.3815)


def one(t, v=None, s=None, instrument='HARPS', reference='A', source='X', frame='BJD'):
    t = np.asarray(t, float)
    return VelocitySet(source, instrument, reference, t, np.zeros(len(t)) if v is None else np.asarray(v, float), np.ones(len(t)) if s is None else np.asarray(s, float), frame)


def nasa_file(name):
    with open(os.path.join(FIX, name), encoding='utf-8') as f:
        return sources.read_nasa(f.read())


# ---- the orbit --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize('e, w', [(0.0, 90.), (0.3, 20.), (0.51, 187.), (0.93, 301.)])
def test_w_is_batmans_and_the_velocity_falls_through_the_transit(e, w):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0.3, 5.63, 0.07, 9., 87., e, w, [0.1, 0.3], 'quadratic'
    t = np.linspace(-2, 3, 101)
    theirs = batman.TransitModel(p, t).get_true_anomaly()
    ours = orbit.true_anomaly(2 * np.pi * (t - 0.3) / 5.63 + orbit.mean_anomaly(np.pi / 2 - np.radians(w), e), e)
    assert np.abs(np.angle(np.exp(1j * (ours - theirs)))).max() < 1e-5
    before, after = orbit.unit_velocity(np.array([0.299, 0.301]), 5.63, 0.3, e, np.radians(w))
    assert before > after                                       # the star turns towards us as the planet passes in front
    assert orbit.unit_velocity(np.array([0.3]), 5.63, 0.3, e, np.radians(w))[0] == pytest.approx(e * np.cos(np.radians(w)), abs=1e-9)


def test_a_circular_transit_fit_is_stretched_by_g():
    """The a/R* at which a circular orbit gives the eccentric transit's duration, from batman, is g times the true one."""
    def width(a, e, w, inc):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., 10., 0.05, a, inc, e, w, [], 'uniform'
        t = np.linspace(-0.4, 0.4, 20001)
        f = batman.TransitModel(p, t).light_curve(p)
        return np.ptp(t[f < 1 - 0.00125])
    e, w = 0.3, 60.
    g = orbit.stretch(e, np.radians(w))
    assert g == pytest.approx(1.3207, abs=1e-3)
    assert width(20. * g, 0., 90., 90.) == pytest.approx(width(20., e, w, 90.), rel=0.005)


def test_the_marginal_likelihood_is_that_of_the_full_covariance_matrix():
    rng = np.random.default_rng(0)
    t = np.sort(np.concatenate([rng.uniform(n, n + 0.2, 4) for n in (1, 2, 4, 7, 11, 12)]))
    v, instrument = rng.normal(0, 5, 24), np.repeat([0, 1], 12)
    fit = orbit.Orbit(t, v, np.full(24, 2.), instrument, 3., 0., 0.1, trend=1, others=[(5., np.nan, 2), (7., 1., 1)])
    assert fit.with_night and fit.names == ['Tc', 'e', 'w', 'jitter 0', 'jitter 1', 'night'] and fit.fixed.shape[1] == 2 + 1 + 4 + 1
    q = np.array([0.1, 0.3, 1., 1., 2., 3.])
    X = np.column_stack([orbit.unit_velocity(t, 3., 0.1, 0.3, 1.), fit.fixed])
    C = np.diag(4 + np.array([1., 2.])[instrument] ** 2) + 9. * (fit.night[:, None] == fit.night[None]) + orbit.WIDE ** 2 * X @ X.T
    expected = -0.5 * (fit.r @ np.linalg.solve(C, fit.r) + np.linalg.slogdet(2 * np.pi * C)[1])
    assert fit.loglike(q) == pytest.approx(expected, abs=1e-4)


def test_nights_are_counted_for_each_instrument_and_start_after_a_gap():
    t = np.array([1.9, 2.0, 2.1, 3.0, 2.05, 9.])
    assert orbit.nights(t, np.array([0, 0, 0, 0, 1, 1])).tolist() == [0, 0, 0, 1, 2, 3]


def made(e, w, K=100., n=70, P=4.1, seed=3, noise=4., t0=2455000.):
    rng = np.random.default_rng(seed)
    t = t0 + np.sort(rng.uniform(0, 300, n))
    return t, orbit.unit_velocity(t, P, t0 + 1.3, e, w) * K + rng.normal(0, noise, n), np.full(n, 3.)


def test_an_injected_orbit_is_recovered_through_a_process_of_its_own():
    t, v, s = made(0.4, 2.0)
    v[35:] -= 250.
    job = dict(t=t, v=v, s=s, instrument=np.arange(70) // 35, P=4.1, Tc=2455001.3, Tc_err=0.001, trend=0, others=np.zeros((0, 3)))
    fit = V.fit_apart(job, 60, 1)
    draws = fit['eccentric draws']
    for column, true in ((0, 100.), (2, 0.4), (3, 2.0)):
        middle, error = V.spread(draws[:, column])
        assert abs(middle - true) < 4 * error and error < 0.05 * true
    assert fit['eccentric logz'] - fit['circular logz'] > 20


def test_a_fit_whose_process_is_killed_is_a_failure_that_can_be_caught(monkeypatch):
    def killed(command, **kwargs):
        return subprocess.CompletedProcess(command, -signal.SIGSEGV, '', '')
    monkeypatch.setattr(subprocess, 'run', killed)
    with pytest.raises(V.FitFailed, match='SIGSEGV'):
        V.fit_apart({}, 10, 1)


def test_the_fit_imports_nothing_from_firefly():
    code = f"import sys, runpy; sys.argv = ['x']; runpy.run_path({orbit.__file__!r}, run_name='not main'); print([m for m in sys.modules if m.startswith('firefly')])"
    assert subprocess.run([sys.executable, '-I', '-c', code], capture_output=True, text=True).stdout.strip() == '[]'


# ---- the traps --------------------------------------------------------------------------------------------------

def rvbank(star):
    with open(os.path.join(FIX, 'rvbank_rows.csv'), encoding='utf-8') as f:
        return sources.RVBank().read(f, star)


def test_the_rvbank_finds_a_star_by_position_whatever_it_is_called():
    (found,) = rvbank(HD3167)
    assert len(found) == 52 and found.family == 'HARPS'
    (wasp18,) = rvbank(Star('WASP-18', 24.3543, -45.6778))        # HD 10069 in the RVBank
    assert len(wasp18) == 73
    assert rvbank(Star('WASP-43', 154.9082, -9.8064)) == []


def test_fillers_do_not_reach_the_fit():
    """WASP-16 has a velocity of 1e8 m/s in the RVBank, which ended the prototype's fit with a segmentation fault."""
    (raw,) = rvbank(Star('WASP-16', 214.6829, -20.2756))
    assert np.abs(raw.v).max() > 9e7
    kept, dropped = sources.clean(raw)
    assert dropped == 1 and np.ptp(kept.v) < 1000
    kept, dropped = sources.clean(one([2455001., 2455002, 2455003, 2455004, 2455004], v=[1, np.nan, 3, 4, 4], s=[1, 1, -9999999, 1, 1]))
    assert kept.t.tolist() == [2455001., 2455004.] and dropped == 3


def test_day_counts_are_recognised_by_their_size_or_refused():
    header, rows = nasa_file('UID_0043587_RVC_001.tbl')           # Fischer et al. 2008: from 12219, and the header says "JD"
    assert header['TIME_REFERENCE_FRAME'] == 'JD' and rows[0, 0] == pytest.approx(12219.138, abs=1e-3)
    assert sources.julian_days(rows[:, 0], 'JD')[0] == pytest.approx(2452219.138, abs=1e-3)
    full = np.array([2452219.1, 2452300.])
    assert (sources.julian_days(full, 'BJD') == full).all()
    assert sources.julian_days([55000., 55001.], 'MJD')[0] == 2455000.5
    for bad, frame in (([4000., 5000.], 'JD'), ([55000., 55001.], 'JD'), ([2455000., 12219.], 'JD')):
        with pytest.raises(ValueError, match='recognised'):
            sources.julian_days(bad, frame)


def nasa_set(name):
    header, rows = nasa_file(name)
    return sources.clean(VelocitySet('NASA', header['INSTRUMENT'], header['REFERENCE'], *rows.T, frame=header['TIME_REFERENCE_FRAME']))[0]


def test_the_same_observations_are_used_once():
    marcy, howard, fischer = (nasa_set(f'UID_0043587_RVC_00{n}.tbl') for n in (3, 8, 1))
    assert sources.shared(marcy.t, howard.t) > 0.9
    kept, left = sources.choose([marcy, howard, fischer])
    assert [k.reference for k in kept] == [marcy.reference, fischer.reference] and left[0][0] is howard and 'has more' in left[0][1]
    renamed = one(marcy.t + 0.004, instrument='Some spectrograph', reference='B')       # another name, and times without the light-travel correction
    kept, left = sources.choose([marcy, renamed])
    assert len(kept) == 1 and 'the same observations' in left[0][1]
    twice = [one(np.arange(20) + 0.5, instrument='MARVELS', reference='T'), one(np.arange(20) + 0.5, instrument='MARVELS', reference='T')]      # one paper's two pipelines
    assert len(sources.choose(twice)[0]) == 1


def test_a_papers_files_from_before_and_after_an_upgrade_stay_together():
    before, after = one(np.arange(20.), instrument='pre-upgrade Keck HIRES', reference='H'), one(np.arange(100., 130), instrument='post-upgrade Keck HIRES', reference='H')
    other = one(np.arange(200., 240), instrument='HIRES', reference='F')
    kept, left = sources.choose([before, other, after])
    assert {id(k) for k in kept} == {id(before), id(after)} and left[0][0] is other


def test_harps_is_two_instruments_from_june_2015():
    (found,) = rvbank(HD3167)
    parts = sources.split_upgrades([found])
    assert [p.instrument for p in parts] == ['HARPS before June 2015', 'HARPS after June 2015'] and [len(p) for p in parts] == [2, 50]
    assert parts[0].t.max() < 2457163.9 and parts[1].t.min() > 2457170.5
    assert [p.instrument for p in sources.split_upgrades([one([2453000., 2453300.], instrument='HIRES')])] == ['HIRES before August 2004', 'HIRES after August 2004']
    assert len(sources.split_upgrades([one([2457000., 2457300.], instrument='HARPS-N')])) == 1


def test_velocities_within_the_transit_are_left_out():
    sophie = nasa_set('UID_0080076_RVC_004.tbl')                  # HAT-P-2: two nights were spent on transits (Loeillet et al. 2008)
    kept, notes = V.usable([sophie], 5.63346772, 2459068.90605, 4.13 / 24)
    phase = (kept[0].t - 2459068.90605 + 2.8) % 5.63346772 - 2.8
    assert len(kept[0]) == 26 and np.abs(phase).min() > 0.5 * 4.13 / 24 and 'Left out 37 velocities measured during a transit' in notes[0]


def test_an_instrument_with_too_few_velocities_is_left_out():
    kept, notes = V.usable([one([2455000.5, 2455001.5]), one([2455000.5, 2455001.5, 2455002.5], instrument='B')], 100., 2455050., 0.1)
    assert [k.instrument for k in kept] == ['B'] and 'too few' in notes[0]


def test_plain_julian_dates_are_refused_only_where_light_travel_matters():
    t = 2455000.5 + np.arange(30.)
    fast, slow = one(t, v=300 * np.sin(t), s=np.full(30, 5.), frame='JD'), one(t, v=3 * np.sin(t), s=np.full(30, 1.), frame='JD')
    kept, notes = V.usable([fast, slow], 0.9, 2455000.05, 0.02)
    assert kept[0].s[0] == 1. and len(kept) == 1 and 'plain Julian dates' in ' '.join(notes)
    fast.frame = 'BJD'
    assert len(V.usable([fast], 0.9, 2455000.05, 0.02)[0]) == 1


def test_the_other_star_of_a_binary_is_not_the_host():
    """HIRES has HD 75732 B (31 velocities) at the very position of HD 75732."""
    table = pd.DataFrame(dict(target_name=['HD75732', 'HD75732B', 'WASP-77A', 'WASP-2b'], s_ra=133.14921, s_dec=28.33082, t_min=51544.5))
    assert sources.targets_of(Star('55 Cnc', 133.14921, 28.33082), table).tolist() == [True, False, True, True]
    assert sources.targets_of(Star('HD 75732 B', 133.14921, 28.33082), table).tolist() == [True, True, True, True]


def test_velocities_that_are_not_in_metres_a_second_are_refused():
    with pytest.raises(ValueError, match='km/s'):
        sources.read_nasa("\\VALUE_UNITS = \"km/s\"\n 2455000.5 1.0 0.1\n")


VIZIER = ('#INFO\n\nName\tBJD\tRV\te_RV\n \td\tm/s\tm/s\n-----\t-------\t---\t---\nHD1\t2455000.5\t1.5\t0.5\nHD1\t2455001.5\t2.5\t0.5\n\n')


def test_a_vizier_answer_is_read_and_an_error_page_is_not(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    (table,) = sources.read_vizier(VIZIER)
    assert table['RV'].tolist() == ['1.5', '2.5'] and sources.read_vizier('<html>\n<p>404</p>\n</html>') == []
    asked = []

    def download(url, timeout, sock):
        asked.append(url)
        return b'<html>not here</html>' if 'unistra' in url else VIZIER.encode()
    monkeypatch.setattr(archive, '_download', download)
    assert len(sources.Hires().table('x.tsv', ['BJD'], **{'-source': 'J/AJ/153/208/table1'})) == 2 and len(asked) == 2       # the mirror was asked, and the error page not kept
    assert len(sources.Hires().table('x.tsv', ['BJD'])) == 2 and len(asked) == 2                                                # from the cache


def test_the_index_of_nasas_files_finds_a_star_by_either_name(monkeypatch):
    monkeypatch.setattr(sources.NasaFiles, 'read', lambda self, file: file)
    files = sources.NasaFiles().find(Star('HAT-P-2'))
    assert files == [f'UID_0080076_RVC_00{n}.tbl' for n in range(1, 6)]         # four of them are under HD 147506
    assert len(sources.NasaFiles().find(Star('55 Cnc'))) == 9 and sources.NasaFiles().find(Star('WASP-1')) != sources.NasaFiles().find(Star('WASP-12'))


def test_a_source_that_is_down_is_a_line_and_the_others_are_used(capsys):
    class Down:
        name = 'Down'

        def find(self, star):
            raise TimeoutError('no answer')

    class Up:
        name = 'Up'

        def find(self, star):
            return [one([2455000.5, 2455001.5]), one([4000., 5000.], instrument='odd')]
    sets, _, failed = sources.find_all(HD3167, [Down, Up])
    said = capsys.readouterr().out
    assert len(sets) == 1 and failed == ['Down'] and 'Unable to use Down (TimeoutError: no answer)' in said and 'Left out odd' in said


# ---- what the numbers mean --------------------------------------------------------------------------------------

def draws(e, error, w=60., n=4000):
    rng = np.random.default_rng(1)
    return np.abs(rng.normal(100, 1, n)), np.abs(rng.normal(e, error, n)), np.radians(rng.normal(w, 5, n))


def test_the_rule_for_an_eccentric_orbit():
    def grade(e, error, w=60., ln_bayes=10., tide=1., n=60, nights=20, problems=()):
        return V.judge(*draws(e, error, w), ln_bayes, tide, n, nights, problems)[0]
    assert grade(0.3, 0.02) == 'eccentric'
    assert grade(0.3, 0.02, ln_bayes=2.9) == 'not determined'                       # HD 3167 b: errors alone are not enough
    assert grade(0.03, 0.01, ln_bayes=2.9) == 'circular'
    assert grade(0.3, 0.2) == 'not determined'
    assert grade(0.02, 0.002, w=268., tide=1.) == 'circular'                        # e K = 2.0 m/s, just under twice the tide
    assert grade(0.05, 0.002, w=268., tide=1.) == 'eccentric'                       # too large for a tide
    assert grade(0.02, 0.002, w=200., tide=1.) == 'eccentric'
    assert grade(0.05, 0.002, w=268., tide=np.nan) == 'circular'                    # the star is not known: a tide cannot be ruled out
    assert grade(0.3, 0.02, n=29) == grade(0.3, 0.02, nights=7) == grade(0.3, 0.02, problems=['x']) == 'not judged'


def test_w_near_zero_is_averaged_as_an_angle():
    middle, error = V.direction(np.radians([350., 10., 5., 355.]))
    assert min(middle, 360 - middle) < 1 and error < 10


def test_the_gravity_of_hd_209458_b_is_that_of_southworth_et_al():
    """Table 1 and Section 3 of arXiv:0704.1570: r* 0.11405, rp 0.01377, i 86.677, K 85.1 give 9.28 +- 0.15 m/s2."""
    assert V.gravity(85.1, 3.52474859, 0., 1 / 0.11405, 0.01377 / 0.11405, 86.677) == pytest.approx(9.28, abs=0.03)


def test_mass_and_amplitude_are_each_others_inverse_and_right_for_jupiter():
    assert V.amplitude(1., 4332.6, 1.) == pytest.approx(12.5, abs=0.1)
    K = V.amplitude(10., 0.94, 1.3)
    assert V.planet_mass(np.array([K]), 0.94, 1.3, 0., 1.)[0] == pytest.approx(10., rel=1e-6)


def test_the_tide_on_wasp_18_is_that_of_arras_et_al():
    """Table 1 of arXiv:1107.6005: 10.11 Jupiter masses, 0.94 d, 1.24 and 1.36 solar give 31.94 m/s, from all orders of their Eq. 15; Eq. 17, used here, keeps the largest (theirs is good to a factor of 2 in any case)."""
    assert V.tidal_amplitude(10.11, 1.24, 1.36, 0.94145) == pytest.approx(31.94, rel=0.08)


# ---- the whole function -----------------------------------------------------------------------------------------

ROW = dict(pl_name='Made b', tic_id='TIC 1', pl_orbper=4.1, pl_orbpererr1=1e-6, pl_tranmid=2455001.3, pl_tranmiderr1=1e-4, pl_trandur=3., pl_orbincl=88., pl_orbsmax=0.05, pl_radj=1., pl_bmassj=0.8, pl_orbeccen=0.,
           st_mass=1., st_rad=1., st_masserr1=np.nan, st_raderr1=0.01, ra=10., dec=10.)
GEOMETRY = ('default_flag,pl_ratdor,pl_ratdorerr1,pl_ratdorerr2,pl_ratror,pl_ratrorerr1,pl_ratrorerr2,pl_orbincl,pl_orbinclerr1,pl_orbinclerr2,pl_pubdate,pl_refname\n'
            '1,,,,0.1,0.001,-0.001,88,0.5,-0.5,2024-01,<a href=x>No a</a>\n0,10,0.1,-0.1,0.1,0.001,-0.001,88,0.5,-0.5,2020-01,<a href=x>Old</a>\n0,10.7,0.2,-0.2,0.1,0.001,-0.001,88,0.5,-0.5,2023-05,<a href=x>Newe&amp;st</a>\n')


@pytest.fixture
def made_star(monkeypatch, tmp_path):
    """The archive with one planet, no network, and a source whose sets the test fills."""
    monkeypatch.chdir(tmp_path)
    catalog = archive.ArchiveCatalog()
    catalog.nasa = pd.DataFrame([ROW, dict(ROW, pl_name='Made c', pl_orbper=30., pl_bmassj=0.5, pl_tranmid=np.nan, pl_orbpererr1=0.001), dict(ROW, pl_name='Made d', pl_orbper=8., pl_bmassj=1e-5), dict(ROW, pl_name='Else b')])
    monkeypatch.setattr(archive, 'catalog', catalog)
    monkeypatch.setattr(archive, '_download', lambda url, timeout, sock: GEOMETRY.encode())
    found = []

    class Here:
        name = 'Here'

        def find(self, star):
            assert star.name == 'Made'
            return found
    monkeypatch.setattr(sources, 'SOURCES', [Here])
    return found


def test_a_run_from_the_name_to_the_files(made_star, capsys):
    t, v, s = made(0.35, 2.0, n=90)
    v = v + 40 * np.sin(2 * np.pi * t / 30. + 1)                    # planet c
    made_star += [one(t[:45], v[:45], s[:45], 'HARPS', 'Paper A'), one(t[45:], v[45:] + 900, s[45:], 'SOPHIE', 'Paper B')]
    r = V.velocities('made b', nlive=60)
    said = capsys.readouterr().out
    assert r['orbit'] == 'eccentric' and abs(r['e'][0] - 0.35) < 4 * r['e'][1] and r['others'] == ['Made c']
    assert abs(r['K'][0] - 100) < 4 * r['K'][1] and abs(r['w'][0] - np.degrees(2.0)) < 4 * r['w'][1]
    assert r['geometry']['reference'] == 'Newe&st' and r['geometry']['a'] == 10.7        # the default row has no a/R*: the newest complete one
    assert r['gravity'][0] == pytest.approx(V.gravity(r['K'][0], 4.1, r['e'][0], 10.7, 0.1, 88.), rel=0.02)
    assert r['mass'][0] == pytest.approx(float(V.planet_mass(np.array([r['K'][0]]), 4.1, 1., r['e'][0], np.sin(np.radians(88)))[0]), rel=0.02) and r['mass'][1] / r['mass'][0] > 0.03      # the star's mass has no error: the floor
    assert r['ephemeris']['Tc_err'] * 86400 > 69                    # the sources do not say whether their times are UTC or TDB
    assert 'Orbit: eccentric' in said and 'the planet\'s is 180 away' in said and 'Paper A (X)' in r['references'][0]
    folder = os.path.join('firefly_runs', 'velocities', 'Made b')
    assert sorted(os.listdir(folder)) == ['Made b velocities.png', 'result.json', 'velocities.csv']
    with open(os.path.join(folder, 'result.json')) as f:
        text = f.read()
    assert json.loads(text)['orbit'] == 'eccentric' and 'NaN' not in text
    assert len(pd.read_csv(os.path.join(folder, 'velocities.csv'))) == r['velocities']


def test_no_velocities_too_few_and_a_failed_fit_are_sentences(made_star, monkeypatch, capsys):
    run = V.velocities
    assert run('Made b') is None and 'No public radial velocities of Made were found' in capsys.readouterr().out
    t, v, s = made(0., 1.5, n=9)
    made_star.append(one(t, v, s))
    assert run('Made b') is None and 'too few to fit' in capsys.readouterr().out
    made_star[:] = [one(*made(0., 1.5, n=40))]

    def fails(*a):
        raise V.FitFailed('its process was ended by SIGSEGV')
    monkeypatch.setattr(V, 'fit_apart', fails)
    assert run('Made b') is None and 'Unable to fit the velocities: its process was ended by SIGSEGV.' in capsys.readouterr().out
    assert not os.path.exists(os.path.join('firefly_runs', 'velocities'))


def test_what_cannot_be_measured_is_null_in_the_json_and_no_gravity_is_made_up(made_star, monkeypatch, capsys):
    made_star.append(one(*made(0., 1.5, n=40)))
    archive.catalog.nasa.loc[:, ['st_mass', 'st_rad']] = np.nan
    monkeypatch.setattr(archive, '_download', lambda *a: (_ for _ in ()).throw(OSError('down')))
    r = V.velocities('Made b', nlive=50)
    assert 'gravity' not in r and 'mass' not in r and r['geometry'] is None and 'Unable to read the transit parameters' in capsys.readouterr().out
    with open(os.path.join('firefly_runs', 'velocities', 'Made b', 'result.json')) as f:
        assert json.load(f)['conditions']['tidal_amplitude'] is None


def test_other_planets_that_cannot_be_removed_keep_e_from_being_judged(made_star):
    catalog = archive.catalog
    t = 2455000. + np.linspace(0, 1000, 60)
    others, names, problems = V.other_planets('Made b', catalog, t, np.full(60, 3.), 1.)
    assert names == ['Made c'] and not problems and np.isnan(others[0][1]) and others[0][2] == 1       # d is too light to show
    catalog.nasa.loc[catalog.nasa['pl_name'] == 'Made c', ['pl_orbpererr1', 'pl_orbeccen']] = 0.5, 0.3
    assert 'Made c cannot be removed' in V.other_planets('Made b', catalog, t, np.full(60, 3.), 1.)[2][0]
    catalog.nasa.loc[catalog.nasa['pl_name'] == 'Made c', 'pl_orbpererr1'] = 0.001
    assert V.other_planets('Made b', catalog, t, np.full(60, 3.), 1.)[0][0][2] == 2                       # eccentric: with its second harmonic
    assert V.other_planets('Made b', catalog, 2455000. + np.linspace(0, 20, 60), np.full(60, 3.), 1.)[0] == []      # longer than the velocities span: the trend's


def test_a_star_whose_mass_is_hardly_known_gives_no_nan():
    """WASP-14's archive mass has an error that takes some draws below zero."""
    row = dict(ROW, st_mass=1.0, st_masserr1=0.6)
    with np.errstate(all='raise'):
        out = V.derived(np.random.default_rng(1).normal(100, 1, 4000), np.zeros(4000), 4.1, None, row, 1)
    assert np.isfinite(out['mass']).all() and np.isfinite(out['density']).all() and 'gravity' not in out
