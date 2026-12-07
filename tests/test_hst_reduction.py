"""
Finding and reducing HST visits (ADR 0012): the parts that do not need Iraclis.
The MAST table is the real one for programme 13467, G141 exposures (WASP-43 b and others).
"""
import decimal
import json
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.hst_reduction import (ATTEMPTS, DEAD_PROXY, EXPORT_SCRIPT, NUMPY_GLOBALS, assemble,
                                   choose_files, contained_environment, load_restricted,
                                   package_directories, parameters_text, prepare_calibration,
                                   run_iraclis, select_visits, check_download)
from firefly.missions.external import load_entries

FIX = Path(__file__).parent / 'fixtures'
# WASP-43 b from the NASA archive through Firefly's priors on 2026-12-07
T0, P, T14 = 2455528.86774, 0.813475, 69.552
MJD_OFFSET = 2400000.5


# three dedicated transit visits and two long phase-curve visits that hold a transit after
# their first orbit (icczb8's falls in its first orbit)
EXPECTED_KEPT = ['iccza7', 'iccza9', 'iccz30', 'iccz31', 'iccz32']
EXPECTED_LEFT_OUT = ['iccz34', 'iccz35', 'iccz37', 'iccz38', 'iccz39', 'iccz53', 'iccza8',
                     'icczb7', 'icczb8', 'icczb9']


@pytest.fixture(scope='module')
def mast():
    return pd.read_csv(FIX / 'mast_13467_g141.csv')


def wasp43(mast):
    return mast[mast['target_name'] == 'WASP-43']


def test_the_three_primary_transits_of_the_programme_are_found(mast):
    kept, _ = select_visits(wasp43(mast), T0, P, T14)
    names = [v['visit'] for v in kept]
    assert {'iccz30', 'iccz31', 'iccz32'} <= set(names)
    for v in kept:
        assert v['start'] < v['transit'] < v['end'] and v['orbits'] >= 2
    assert names == sorted(names, key=lambda n: [k['start'] for k in kept
                                                 if k['visit'] == n][0])


def test_visits_that_hold_no_whole_transit_are_left_out_with_a_reason(mast):
    kept, left = select_visits(wasp43(mast), T0, P, T14)
    reasons = dict(left)
    assert set(reasons) | {v['visit'] for v in kept} == set(
        wasp43(mast).query("~obs_id.str.startswith('hst_')")['obs_id'].str[:6])
    assert 'no whole transit after the first orbit' in reasons.values()


def test_the_visits_recorded_on_2026_12_07_are_these(mast):
    kept, left = select_visits(wasp43(mast), T0, P, T14)
    assert [v['visit'] for v in kept] == EXPECTED_KEPT
    assert sorted(v for v, _ in left) == EXPECTED_LEFT_OUT
    assert dict(left)['iccz37'] == 'fewer than two orbits'


def synthetic_visit(transit, orbit_starts=(0., 0.0694, 0.1389, 0.2083), exposures=18):
    """One visit of 4 orbits, an exposure every 2.3 minutes; MJD, with a transit at `transit`."""
    rows = []
    for k, s in enumerate(orbit_starts):
        for i in range(exposures):
            t = 56000.0 + s + i * 0.0016
            rows.append(dict(obs_id=f'ivis{k:02d}{i:02d}q', filters='G141', t_min=t,
                             t_max=t + 0.0015))
    return pd.DataFrame(rows)


def test_a_transit_in_the_orbit_that_is_dropped_is_not_enough():
    visit = synthetic_visit(None)
    # the transit in the gap after orbit 1, the window inside the visit but before orbit 2
    # (which is where the fit starts)
    first = 56000.0 + 0.06
    kept, left = select_visits(visit.assign(obs_id=visit.obs_id.str[:4] + 'x'),
                               first + MJD_OFFSET, 10.0, T14)
    assert kept == [] and left == [('ivisx', 'no whole transit after the first orbit')]
    # the same visit with the transit in orbit 2 is kept
    second = 56000.0 + 0.1389 + 0.0144
    kept, _ = select_visits(visit.assign(obs_id=visit.obs_id.str[:4] + 'x'),
                            second + MJD_OFFSET, 10.0, T14)
    assert [v['visit'] for v in kept] == ['ivisx']


def test_a_visit_with_a_secondary_eclipse_is_left_out():
    visit = synthetic_visit(None).assign(obs_id=lambda d: d.obs_id.str[:4] + 'x')
    transit = 56000.0 + 0.1389 + 0.0144
    # a period that puts the eclipse in the last orbit
    P_ecl = 2 * (56000.0 + 0.2083 + 0.0144 - transit)
    kept, left = select_visits(visit, transit + MJD_OFFSET, P_ecl, T14)
    assert kept == [] and left == [('ivisx', 'a secondary eclipse falls in the visit')]


def test_a_transit_in_the_gap_between_visits_is_not_found(mast):
    # a period that puts every transit half a period away from the real ones
    kept, _ = select_visits(wasp43(mast), T0 + P / 2, P, T14)
    real, _ = select_visits(wasp43(mast), T0, P, T14)
    assert {v['visit'] for v in kept} != {v['visit'] for v in real}


def test_composite_products_and_other_filters_are_ignored(mast):
    rows = wasp43(mast)
    only_composites = rows[rows['obs_id'].str.startswith('hst_')]
    assert len(only_composites) > 0
    assert select_visits(only_composites, T0, P, T14) == ([], [])
    other = rows.assign(filters='F126N')
    assert select_visits(other, T0, P, T14) == ([], [])


def test_another_target_in_the_programme_is_not_mixed_in(mast):
    assert set(mast['target_name']) > {'WASP-43'}
    kept, _ = select_visits(wasp43(mast), T0, P, T14)
    others = {v for v in mast[mast['target_name'] != 'WASP-43']['obs_id'].str[:6]}
    assert not {v['visit'] for v in kept} & others


def test_a_longer_transit_needs_a_longer_visit(mast):
    few, _ = select_visits(wasp43(mast), T0, P, T14)
    fewer, _ = select_visits(wasp43(mast), T0, P, 10 * T14)
    assert len(fewer) < len(few)


def test_the_pickle_check_lets_plain_data_through():
    data = {'files': {'a': {'link': 'https://x', 'local_path': 'db/a'}}, 'frequency': 7}
    for protocol in (2, 4, 5):
        assert load_restricted(pickle.dumps(data, protocol=protocol)) == data


def test_the_pickle_check_allows_only_the_numpy_array_the_ephemeris_tables_hold():
    # the tables were written by an older numpy, with these module names
    table = {5: np.arange(4.)}
    data = pickle.dumps(table, protocol=2).replace(b'numpy._core.multiarray',
                                                   b'numpy.core.multiarray')
    assert b'numpy.core.multiarray' in data
    with pytest.raises(ValueError, match='not allowed'):
        load_restricted(data)
    assert np.array_equal(load_restricted(data, NUMPY_GLOBALS)[5], table[5])


@pytest.mark.parametrize('protocol', [2, 4])
def test_the_pickle_check_refuses_any_other_global(protocol):
    # protocol 4 imports it with STACK_GLOBAL rather than GLOBAL
    with pytest.raises(ValueError, match='Decimal'):
        load_restricted(pickle.dumps(decimal.Decimal('1.5'), protocol=protocol),
                        NUMPY_GLOBALS)


@pytest.mark.parametrize('protocol', [2, 4])
def test_the_pickle_check_refuses_a_call_before_it_runs(tmp_path, protocol):
    class Boom:
        def __reduce__(self):
            return (open, (str(tmp_path / 'ran'), 'w'))
    with pytest.raises(ValueError, match='open'):
        load_restricted(pickle.dumps(Boom(), protocol=protocol), NUMPY_GLOBALS)
    assert not (tmp_path / 'ran').exists()


def test_the_subprocess_cannot_reach_the_network(tmp_path):
    env = contained_environment(tmp_path)
    code = ("import urllib.request as u\n"
            "print(sorted(u.getproxies().items()))\n"
            "try: u.urlopen('http://example.invalid/', timeout=5)\n"
            "except Exception as e: print('ERR', e)\n")
    out = subprocess.run([sys.executable, '-I', '-c', code], env=env, capture_output=True,
                         text=True, timeout=60).stdout
    assert DEAD_PROXY in out
    # refused by the proxy, not a failed name lookup, so the request really went there
    assert 'refused' in out.lower()


def test_the_environment_puts_the_home_in_the_cache_and_keeps_no_other_proxy(tmp_path, monkeypatch):
    monkeypatch.setenv('https_proxy', 'http://corporate:3128')
    monkeypatch.setenv('NO_PROXY', 'mast.stsci.edu')
    env = contained_environment(tmp_path)
    assert env['HOME'] == str(tmp_path)
    assert env['https_proxy'] == env['HTTPS_PROXY'] == DEAD_PROXY
    assert env['NO_PROXY'] == '' and env['no_proxy'] == ''


def test_a_folder_with_a_space_is_refused_because_iraclis_would_cut_it():
    with pytest.raises(ValueError, match='space'):
        parameters_text('/runs/WASP-43 b/visit_iccz30')


def test_the_parameter_file_names_the_visit_and_does_not_fit():
    text = parameters_text('/data/visit_iccz31')
    lines = dict(line.split(None, 1) for line in text.splitlines() if line.strip())
    assert lines['data_directory'].strip() == '/data/visit_iccz31'
    assert lines['reduction'].strip() == lines['extraction'].strip() == 'True'
    assert lines['fitting_white'].strip() == lines['fitting_spectrum'].strip() == 'False'


# ---- calibration files, with a fake session in place of the network

def fits_bytes():
    return b'SIMPLE  =                    T' + b' ' * 60


class FakeSession:
    """requests.Session stand-in: serves `files` by URL and records every call."""

    def __init__(self, files):
        self.files, self.calls = files, []

    def get(self, url, **kwargs):
        self.calls.append((url, kwargs))
        return FakeResponse(self.files, url)


class FakeResponse:
    def __init__(self, files, url):
        self.files, self.url = files, url

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def raise_for_status(self):
        if self.url not in self.files:
            import requests
            raise requests.HTTPError(f'404 for {self.url}')

    def iter_content(self, size):
        data = self.files[self.url]
        for i in range(0, len(data), size):
            yield data[i:i + size]


def fake_packages(tmp_path):
    """The two packages' folders, each with its built-in database list and version."""
    packages = {}
    for package, version, name in (('iraclis', '1.5.4', 'hstwfc3'),
                                   ('pylightcurve', '4.0.4', 'ephemerides')):
        folder = tmp_path / 'site' / package
        folder.mkdir(parents=True)
        (folder / '__version__.txt').write_text(version)
        key = '.'.join(version.split('.')[:2])
        (folder / '__databases__.pickle').write_bytes(
            pickle.dumps({key: {name: f'https://host/{name}.pickle'}}, protocol=2))
        packages[package] = str(folder)
    return packages


def fake_server(bad=None):
    table = {5: np.arange(4.)}
    ephem = pickle.dumps(table, protocol=2).replace(b'numpy._core.multiarray',
                                                    b'numpy.core.multiarray')
    files = {
        'https://host/hstwfc3.pickle': pickle.dumps(
            {'files': {'f': dict(local_path='hstwfc3/flat.fits', link='https://host/flat.fits')},
             'frequency': False}, protocol=2),
        'https://host/flat.fits': fits_bytes(),
        'https://host/ephemerides.pickle': pickle.dumps(
            {'files': {'b': dict(local_path='ephemerides/bjd.pickle', link='https://host/bjd')},
             'frequency': False}, protocol=2),
        'https://host/bjd': ephem,
    }
    files.update(bad or {})
    return FakeSession(files)


def test_the_calibration_home_has_the_layout_iraclis_checks_for(tmp_path):
    session = fake_server()
    home = tmp_path / 'home'
    assert prepare_calibration(home, fake_packages(tmp_path), session) == 2
    assert (home / '.iraclis' / 'hstwfc3' / 'flat.fits').read_bytes() == fits_bytes()
    assert (home / '.pylightcurve4' / 'ephemerides' / 'bjd.pickle').exists()
    # the link file must equal the link exactly, or Iraclis resets the database
    assert (home / '.iraclis' / 'hstwfc3_link.txt').read_text() == 'https://host/hstwfc3.pickle'
    for root, name in (('.iraclis', 'hstwfc3'), ('.pylightcurve4', 'ephemerides')):
        assert (home / root / '__databases__.pickle').exists()
        assert (home / root / f'{name}_old.pickle').read_bytes() == \
            (home / root / f'{name}.pickle').read_bytes()
    record = json.loads((home / 'calibration.json').read_text())
    assert set(record) == {'.iraclis/hstwfc3/flat.fits', '.pylightcurve4/ephemerides/bjd.pickle'}
    assert all(len(v['sha256']) == 64 for v in record.values())


def test_certificates_are_always_checked_and_the_second_run_fetches_nothing(tmp_path):
    session = fake_server()
    packages, home = fake_packages(tmp_path), tmp_path / 'home'
    prepare_calibration(home, packages, session)
    assert session.calls and all('verify' not in kw for _, kw in session.calls)
    n = len(session.calls)
    assert prepare_calibration(home, packages, session) == 0
    assert len(session.calls) == n


def test_a_file_that_changed_since_it_was_fetched_is_refused(tmp_path):
    session = fake_server()
    packages, home = fake_packages(tmp_path), tmp_path / 'home'
    prepare_calibration(home, packages, session)
    (home / '.iraclis' / 'hstwfc3' / 'flat.fits').write_bytes(fits_bytes() + b'x')
    with pytest.raises(ValueError, match='has changed'):
        prepare_calibration(home, packages, session)


def test_a_web_page_in_place_of_a_fits_file_is_refused_and_removed(tmp_path):
    session = fake_server({'https://host/flat.fits': b'<!DOCTYPE html><html>sign in</html>'})
    home = tmp_path / 'home'
    with pytest.raises(ValueError, match='not a FITS'):
        prepare_calibration(home, fake_packages(tmp_path), session)
    assert not (home / '.iraclis' / 'hstwfc3' / 'flat.fits').exists()


def test_a_pickle_that_can_run_code_is_refused(tmp_path):
    session = fake_server({'https://host/bjd': pickle.dumps(decimal.Decimal(1), protocol=2)})
    with pytest.raises(ValueError, match='Decimal'):
        prepare_calibration(tmp_path / 'home', fake_packages(tmp_path), session)


def test_a_manifest_that_can_run_code_is_refused_before_any_file_is_fetched(tmp_path):
    session = fake_server({'https://host/hstwfc3.pickle': pickle.dumps(decimal.Decimal(1))})
    with pytest.raises(ValueError, match='Decimal|not usable'):
        prepare_calibration(tmp_path / 'home', fake_packages(tmp_path), session)
    assert not any('flat' in url for url, _ in session.calls)


def test_a_failing_download_is_tried_a_few_times_then_reported(tmp_path):
    session = fake_server()
    del session.files['https://host/flat.fits']
    with pytest.raises(ValueError, match='Cannot download https://host/flat.fits'):
        prepare_calibration(tmp_path / 'home', fake_packages(tmp_path), session)
    assert [u for u, _ in session.calls].count('https://host/flat.fits') == ATTEMPTS


# ---- the files, the run and the conversion

def test_only_the_g141_spectra_and_the_direct_images_are_chosen():
    headers = {'icczn_raw.fits': 'G141', 'icczn_flt.fits': 'G141', 'icczm_flt.fits': 'F126N',
               'icczm_raw.fits': 'F126N', 'hst_13467_x_flt.fits': 'G141', 'hst_13467_y_flt.fits': 'F126N'}
    assert choose_files(headers) == ['icczm_flt.fits', 'icczn_raw.fits']


def test_the_run_uses_a_relative_visit_folder_the_dead_network_and_the_cache(tmp_path,
                                                                           monkeypatch):
    calls = []

    def fake_run(command, **kwargs):
        calls.append((command, kwargs))
        return subprocess.CompletedProcess(command, 0)
    monkeypatch.setattr(subprocess, 'run', fake_run)
    work = tmp_path / 'WASP-43 b HST'
    work.mkdir()
    run_iraclis('/envs/iraclis/bin/python', tmp_path / 'cache', str(work), 'iccz30')
    (reduce, _), (export, _) = calls
    assert reduce[:2] == ['/envs/iraclis/bin/python', '-I'] and 'params_iccz30.txt' in reduce[-1]
    assert export[-3:] == ['visit_iccz30', 'iccz30.csv', 'iccz30.json']
    for _, kw in calls:
        assert kw['cwd'] == str(work)
        assert kw['env']['HOME'] == str(tmp_path / 'cache')
        assert kw['env']['HTTPS_PROXY'] == DEAD_PROXY
    text = (work / 'params_iccz30.txt').read_text()
    assert text.split()[1] == 'visit_iccz30'     # no space reaches Iraclis


def test_a_failing_reduction_names_its_log(tmp_path, monkeypatch):
    monkeypatch.setattr(subprocess, 'run', lambda c, **k: subprocess.CompletedProcess(c, 3))
    with pytest.raises(ValueError, match='iraclis_iccz30.log'):
        run_iraclis('python', tmp_path, str(tmp_path), 'iccz30')


def test_the_export_script_writes_the_white_light_curve(tmp_path):
    folder = tmp_path / 'visit_x'
    (folder / 'results').mkdir(parents=True)
    time = 2456605.2 + 0.0016 * np.arange(6)
    data = dict(bjd_tdb_array=time, spectrum_direction_array=np.array([1., -1] * 3),
                white=dict(flux=1e6 + np.arange(6.), error=np.full(6, 700.),
                           lower_wavelength=11000., upper_wavelength=16500.),
                bin_01=dict(flux=np.zeros(6)))
    with open(folder / 'results' / 'extracted_light_curves.pickle', 'wb') as f:
        pickle.dump(data, f)
    subprocess.run([sys.executable, '-I', EXPORT_SCRIPT, str(folder), str(tmp_path / 'v.csv'),
                    str(tmp_path / 'v.json')], check=True, capture_output=True)
    out = pd.read_csv(tmp_path / 'v.csv')
    assert list(out.columns) == ['Time', 'Flux', 'Flux_err', 'ScanDirection']
    assert (out['Time'] == time).all()          # exact: written with repr
    assert out['ScanDirection'].tolist() == [1, -1, 1, -1, 1, -1]
    assert json.loads((tmp_path / 'v.json').read_text()) == dict(lower=11000., upper=16500.)


def test_the_curves_are_joined_with_a_visit_number_and_one_wfc3_entry(tmp_path):
    for visit, start in (('iccz30', 0.), ('iccz31', 6.)):
        pd.DataFrame(dict(Time=2456605.2 + start + np.arange(3.), Flux=1e6, Flux_err=1e3,
                          ScanDirection=[1, -1, 1])).to_csv(tmp_path / f'{visit}.csv', index=False)
        (tmp_path / f'{visit}.json').write_text(json.dumps(dict(lower=11000., upper=16500.)))
    path = assemble(str(tmp_path), ['iccz30', 'iccz31'])
    entry, = json.loads(Path(path).read_text())
    assert entry['systematics'] == 'wfc3' and entry['time_system'] == 'BJD_TDB'
    assert entry['filter'] == [1100., 1650.]
    joined = pd.read_csv(tmp_path / 'visits.csv')
    assert joined['Visit'].tolist() == [0, 0, 0, 1, 1, 1]
    # the entry is accepted as it is by the external reader
    assert load_entries(path)[0]['columns']['scan'] == 'ScanDirection'


def test_visits_reduced_in_different_bands_are_not_joined(tmp_path):
    for visit, upper in (('a', 16500.), ('b', 16000.)):
        pd.DataFrame(dict(Time=[1.], Flux=[1.], Flux_err=[1.], ScanDirection=[1])).to_csv(
            tmp_path / f'{visit}.csv', index=False)
        (tmp_path / f'{visit}.json').write_text(json.dumps(dict(lower=11000., upper=upper)))
    with pytest.raises(ValueError, match='different bands'):
        assemble(str(tmp_path), ['a', 'b'])


def test_an_interpreter_without_iraclis_is_reported(tmp_path):
    with pytest.raises(ValueError, match='Install Iraclis'):
        package_directories(sys.executable, tmp_path)


def test_a_manifest_that_is_not_a_pickle_is_refused_and_removed(tmp_path):
    session = fake_server({'https://host/hstwfc3.pickle': b'<html>sign in</html>'})
    home = tmp_path / 'home'
    with pytest.raises(ValueError, match='not usable'):
        prepare_calibration(home, fake_packages(tmp_path), session)
    assert not (home / '.iraclis' / 'hstwfc3.pickle').exists()


def test_a_visit_folder_that_is_incomplete_is_not_reduced(tmp_path):
    raw = tmp_path / 'visit_iccz30' / 'raw_data'
    raw.mkdir(parents=True)
    for i in range(3):
        (raw / f'iccz30a{i}q_raw.fits').write_bytes(b'x')
    (raw / 'iccz30b0q_flt.fits').write_bytes(b'x')
    assert check_download(str(tmp_path), 'iccz30', 3) == 4
    with pytest.raises(ValueError, match='3 spectra and 1 direct images, but MAST lists 75'):
        check_download(str(tmp_path), 'iccz30', 75)
    (raw / 'hst_13467_x_flt.fits').write_bytes(b'x')
    with pytest.raises(ValueError, match='delete the folder'):
        check_download(str(tmp_path), 'iccz30', 3)
    with pytest.raises(ValueError):
        check_download(str(tmp_path), 'iccz99', 3)
