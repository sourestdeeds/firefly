"""
CHEOPS light curves from DACE (ADR 0028).

The FITS fixture is a real DACE file, the KELT-11 b reference transit of 2020-03-09 (tests/fixtures/README.md). The
visit list is the real DACE answer for KELT-11. No network is used.
"""
import socket
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from firefly.missions import CheopsMission, FilterSet
from firefly.missions import cheops

FIX = Path(__file__).parent / 'fixtures' / 'cheops' / 'kelt11b_transit_default_V0300.fits'
# NASA Exoplanet Archive composite ephemeris of KELT-11 b (cache of 2026-12-12): independent of the FITS file
T0, PERIOD, DEPTH = 2455498.95898, 4.73620865, 0.0025


def test_time_is_bjd_and_the_transit_is_where_the_archive_says():
    with fits.open(FIX) as hdul:
        frame = cheops.lightcurve_frame(hdul)
    assert list(frame.columns) == ['Time', 'Flux', 'Flux err']
    epoch = round((frame['Time'].mean() - T0) / PERIOD)
    predicted = T0 + epoch * PERIOD
    flux = frame['Flux'] / frame['Flux'][abs(frame['Time'] - predicted) > 0.17].median()
    assert abs(frame['Time'][flux < 1 - 0.5 * DEPTH].mean() - predicted) < 15 / 1440     # found 3 minutes
    assert 0.8 * DEPTH < 1 - flux[abs(frame['Time'] - predicted) < 0.08].median() < 1.2 * DEPTH   # found 0.246 %


def test_the_flag_digits():
    # the digits of EVENT from the last: SAA, temperature, Earth, Moon, Sun, and above them the cosmic ray flag
    event = np.array([0, 1, 10, 100, 900, 1000, 10000, 100000, 200000, 300000, 100001])
    assert cheops.event_ok(event).tolist() == [True, False, False, True, False, False, False, True, True, False, False]


def test_flagged_points_are_dropped_from_the_real_file():
    with fits.open(FIX) as hdul:
        event = np.asarray(hdul[1].data['EVENT'])
        frame = cheops.lightcurve_frame(hdul)
    assert (event != 0).sum() > 0 and len(frame) == int(cheops.event_ok(event).sum()) < len(event)
    assert np.isfinite(frame.values).all() and (frame['Flux'] > 0).all()


def test_an_unknown_time_system_is_refused():
    with fits.open(FIX) as hdul:
        hdul[1].header['TIMESYS'] = 'UTC'
        with pytest.raises(ValueError, match='time system'):
            cheops.lightcurve_frame(hdul)


def test_the_nearest_target_is_chosen_and_a_moving_star_is_still_found():
    # GJ 436: NASA has it at 175.5505363 +26.7030669, DACE at 175.546222 +26.70657, 18.7 arcsec away (1 arcsec a year)
    gj = pd.DataFrame({'file_key': ['a_V0300', 'b_V0300', 'c_V0300'], 'obj_id_catname': ['GJ 436', 'GJ 436', 'Other'],
                       'obj_pos_coordinates_hms_dms': ['175.546222 / 26.70657', '175.54621887207 / 26.7065696716309',
                                                       '175.5600 / 26.7100']})
    near, sep = cheops.nearest_target(gj, 175.5505363, 26.7030669)
    assert near['file_key'].tolist() == ['a_V0300', 'b_V0300'] and sep == pytest.approx(18.7, abs=0.2)
    assert sep < cheops.RADIUS_ARCSEC
    # one star under two names ('KELT-11' and 'KELT-11b') is one target; the table without positions passes through
    kelt = pd.DataFrame({'file_key': ['x', 'y'], 'obj_id_catname': ['KELT-11', 'KELT-11b'],
                         'obj_pos_coordinates_hms_dms': ['161.707260 / -9.399020', '161.707253 / -9.399020']})
    assert len(cheops.nearest_target(kelt, 161.7069053, -9.3993646)[0]) == 2
    assert cheops.nearest_target(kelt.drop(columns='obj_pos_coordinates_hms_dms'), 1., 1.)[1] is None
    assert len(cheops.nearest_target(gj.iloc[0:0], 1., 1.)[0]) == 0


def real_visits():
    keys = '''CH_PR100016_TG009901_V0200 CH_PR100016_TG009901_V0300 CH_PR100016_TG009902_V0200 CH_PR100016_TG009902_V0300
              CH_PR300024_TG000101_V0300 CH_PR300024_TG000101_V0200'''.split()
    return pd.DataFrame({'file_key': keys, 'status_published': True, 'db_lc_available': True})


def test_only_the_newest_version_of_each_visit_is_used():
    table = real_visits()
    out = cheops.newest_versions(table)
    assert out['file_key'].tolist() == ['CH_PR100016_TG009901_V0300', 'CH_PR100016_TG009902_V0300',
                                        'CH_PR300024_TG000101_V0300']
    table.loc[table['file_key'] == 'CH_PR300024_TG000101_V0300', 'status_published'] = False
    assert 'CH_PR300024_TG000101_V0200' in cheops.newest_versions(table)['file_key'].tolist()
    table['db_lc_available'] = False
    assert len(cheops.newest_versions(table)) == 0 and len(cheops.newest_versions(None)) == 0


def test_fetch_yields_one_csv_per_visit_and_registers_the_filter(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cheops, 'visit_table', lambda ra, dec: real_visits().assign(
        obj_id_catname='KELT-11', obj_pos_coordinates_hms_dms='161.70726 / -9.39902'))
    asked = []

    def fake_download(key, folder, attempts=3):
        asked.append(key)
        return str(FIX)

    monkeypatch.setattr(cheops, 'download', fake_download)
    mission = CheopsMission('KELT-11 b', 'run', ra=161.7, dec=-9.4)
    filters = FilterSet()
    out = list(mission.fetch(filters))
    assert asked == ['CH_PR100016_TG009901_V0300', 'CH_PR100016_TG009902_V0300', 'CH_PR300024_TG000101_V0300']
    assert [Path(c).name for _, c in out] == [f'{k}.csv' for k in asked]
    assert all(Path(c).is_file() and len(pd.read_csv(c)) > 1000 for _, c in out)
    assert filters.labels == ['CHEOPS'] and filters.rows[0][1].endswith('Filters/CHEOPS_filter.csv')
    assert Path(filters.rows[0][1]).is_file() and mission.exposure is None
    monkeypatch.setattr(cheops, 'visit_table', lambda ra, dec: real_visits().iloc[0:0])
    assert list(mission.fetch(FilterSet())) == []
    assert 'no public CHEOPS light curves' in capsys.readouterr().out


def test_a_missing_dace_query_says_what_to_install(monkeypatch):
    monkeypatch.setitem(sys.modules, 'dace_query.cheops', None)
    with pytest.raises(ImportError, match='pip install dace-query'):
        cheops._dace()


def test_the_socket_timeout_is_set_only_inside_the_block():
    before = socket.getdefaulttimeout()
    with cheops.deadline(7):
        assert socket.getdefaulttimeout() == 7
    assert socket.getdefaulttimeout() == before


def test_a_failed_query_is_retried_then_raised(monkeypatch):
    calls = []

    class Fake:
        @staticmethod
        def query_region(*a, **k):
            calls.append(1)
            raise ConnectionError('down')

    monkeypatch.setattr(cheops, '_dace', lambda: Fake)
    monkeypatch.setattr(cheops.time, 'sleep', lambda s: None)
    with pytest.raises(ConnectionError):
        cheops.visit_table(161.7, -9.4, attempts=3)
    assert len(calls) == 3


def test_non_positive_and_missing_flux_is_dropped():
    with fits.open(FIX) as hdul:
        good = len(cheops.lightcurve_frame(hdul))
        data = hdul[1].data
        ok = np.flatnonzero(cheops.event_ok(data['EVENT']))
        data['FLUX'][ok[0]] = -5.
        data['FLUX'][ok[1]] = np.nan
        data['FLUXERR'][ok[2]] = np.nan
        assert len(cheops.lightcurve_frame(hdul)) == good - 3


def test_dace_noise_is_hidden_and_errors_are_not(capsys):
    import logging
    log = logging.getLogger('dace-test')
    log.addHandler(logging.StreamHandler(sys.stderr))
    with cheops.quiet_dace():
        print('Download done')
        log.warning('File .dacerc not found')
        log.info('Downloading file on location')
        assert logging.root.manager.disable == logging.WARNING
        log.error('an error is not hidden')            # ERROR is above the disabled level
    out = capsys.readouterr()
    assert out.out == '' and 'dacerc' not in out.err and 'Downloading' not in out.err
    assert 'an error is not hidden' in out.err
    assert logging.root.manager.disable == logging.NOTSET
