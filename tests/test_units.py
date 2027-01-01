"""
Internals that the parity cases cannot reach through the public interface.
No network.
"""
import os
import time

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

from firefly.prior import archive
from firefly.missions.jwst import _read_whtlt
from firefly.retrieval import _clean_ldtk_cache


@pytest.fixture
def downloads(tmp_path, monkeypatch):
    """Run in an empty folder; record fetches instead of downloading."""
    monkeypatch.chdir(tmp_path)
    calls = []

    def fetch(url, timeout, sock_timeout):
        calls.append((timeout, sock_timeout))
        if url == 'down':
            raise TimeoutError
        # a table that passes archive.check_table for 'eu' (60 rows, a name and a period) with a marker column
        return pd.DataFrame({'name': [f'P{i} b' for i in range(60)], 'orbital_period': 1.0, 'a': 1})

    monkeypatch.setattr(archive, '_fetch_csv', fetch)
    return calls


def _age(path, monkeypatch, days):
    then = time.time() - days * 86400
    monkeypatch.setattr(os.path, 'getmtime', lambda p: then)


def test_a_missing_archive_is_downloaded_with_the_patient_timeout(downloads, monkeypatch):
    monkeypatch.setattr(archive, 'ARCHIVE_FIRST_TIMEOUT', 5)
    archive.catalog.refresh_one('url', 'eu')
    assert downloads == [(5, 120)]
    assert pd.read_csv('firefly_runs/data/eu.csv.gz').a.tolist() == [1] * 60


def test_a_fresh_cache_is_not_downloaded_and_a_stale_one_is(downloads, monkeypatch):
    archive.catalog.refresh_one('url', 'eu')
    downloads.clear()
    archive.catalog.refresh_one('url', 'eu')
    assert downloads == []
    _age('firefly_runs/data/eu.csv.gz', monkeypatch, archive.ARCHIVE_MAX_AGE + 1)
    archive.catalog.refresh_one('url', 'eu')
    assert downloads == [(archive.ARCHIVE_TIMEOUT, 15)]


def test_a_failed_update_keeps_the_stale_copy(downloads, monkeypatch, capsys):
    archive.catalog.refresh_one('url', 'eu')
    _age('firefly_runs/data/eu.csv.gz', monkeypatch, 30)
    status = archive.catalog.refresh_one('down', 'eu')
    assert pd.read_csv('firefly_runs/data/eu.csv.gz').a.tolist() == [1] * 60
    assert status[0] == 'stale' and status[1]
    assert capsys.readouterr().out == ''          # refresh() reports, not refresh_one
    assert archive.catalog.refresh_one('down', 'oec')[0] == 'missing'
    assert not os.path.exists('firefly_runs/data/oec.csv.gz')


@pytest.mark.parametrize('reader, columns', [
    ('_read_eu', archive.EU_COLUMNS),
    ('_read_oec', archive.OEC_COLUMNS),
    ('_read_org', archive.ORG_COLUMNS)])
def test_an_archive_with_unknown_columns_loads_empty(tmp_path, reader, columns):
    path = tmp_path / 'x.csv'
    path.write_text('something,else\n1,2\n')
    df = getattr(archive.ArchiveCatalog, reader)(path)
    assert list(df.columns) == columns and df.empty


def test_nirspec_detectors_are_summed_and_a_bad_one_is_left_out():
    n = 20
    t = np.linspace(59000, 59000.1, n)
    good = 100 + np.random.RandomState(0).normal(0, 0.1, n)
    both = Table({'BJD_TDB_NRS1': t, 'whitelight_flux_NRS1': good,
                  'BJD_TDB_NRS2': t, 'whitelight_flux_NRS2': np.r_[np.nan, good[1:]]})
    time_, flux, used = _read_whtlt(both)
    assert used == []
    assert np.isnan(flux[0]) and np.allclose(flux[1:], 2 * good[1:])
    assert np.allclose(time_[1:], t[1:])
    with pytest.raises(ValueError, match='Every detector'):
        _read_whtlt(Table({'BJD_TDB_NRS1': t, 'whitelight_flux_NRS1': -good}))
    _, flux, used = _read_whtlt(Table({'BJD_TDB_NRS1': t, 'whitelight_flux_NRS1': good, 'BJD_TDB_NRS2': t, 'whitelight_flux_NRS2': -good}))
    assert used == ['NRS1'] and np.array_equal(flux, good)
    with pytest.raises(KeyError):
        _read_whtlt(Table({'time': t}))


def test_only_truncated_ldtk_files_are_removed(tmp_path):
    (tmp_path / 'empty.fits').write_bytes(b'')
    (tmp_path / 'full.fits').write_bytes(b'x' * 4096)
    (tmp_path / 'note.txt').write_bytes(b'')
    _clean_ldtk_cache(str(tmp_path))
    assert sorted(p.name for p in tmp_path.iterdir()) == ['full.fits', 'note.txt']


def test_the_tess_search_does_not_set_columns_on_a_slice():
    """
    pandas SettingWithCopyWarning at tess.py: data['dataURL'] was set on a slice of the search result.
    pandas 3 (copy-on-write) cannot raise it, so under pandas 3 this passes with or without the fix; the fix was
    checked on pandas 2.2.3, where the slice raised it and .copy() did not.
    """
    import warnings
    from types import SimpleNamespace
    import pandas as pd
    from firefly.missions.tess import TessMission
    search = pd.DataFrame({'obs_id': ['a-s0001-x', 'b-s0002-x'], 'target_name': ['1', '1'],
                           'dataURL': ['mast:a.fits', 'mast:b_dvt.fits'], 't_exptime': [120, 120],
                           'provenance_name': ['SPOC'] * 2, 'project': ['TESS'] * 2, 'sequence_number': [1, 2]})
    mission = TessMission('X b', 'firefly_runs/X b', tic_id='1')
    mission._query = lambda: SimpleNamespace(to_pandas=lambda: search)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        data = mission._search()
    assert data['dataURL'].tolist() == ['https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:a.fits']
