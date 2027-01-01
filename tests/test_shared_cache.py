'''ADR 0094: downloads are shared between run folders.'''
import os
import time

import pandas as pd
import pytest

from firefly.prior import archive
from firefly.utils import cache


@pytest.fixture
def folders(tmp_path, monkeypatch):
    '''A shared cache, two run folders and a download which counts its calls.'''
    monkeypatch.setenv('FIREFLY_CACHE', str(tmp_path / 'shared'))
    calls = []

    def fetch(url, timeout=0, sock_timeout=0):
        calls.append(url)
        if url == 'down':
            raise TimeoutError
        return pd.DataFrame({'name': [f'P{i} b' for i in range(60)], 'orbital_period': float(len(calls))})

    monkeypatch.setattr(archive, '_fetch_csv', fetch)
    for name in ('one', 'two'):
        (tmp_path / name).mkdir()

    def enter(name):
        monkeypatch.chdir(tmp_path / name)
    return enter, calls, tmp_path


def period(path='firefly_runs/data/eu.csv.gz'):
    return pd.read_csv(path).orbital_period[0]


def test_a_second_folder_is_filled_from_the_first_and_downloads_nothing(folders):
    enter, calls, root = folders
    enter('one')
    assert archive.catalog.refresh_one('url', 'eu') == ('downloaded', '')
    enter('two')
    assert archive.catalog.refresh_one('url', 'eu') == ('current', '') and calls == ['url'] and period() == 1
    assert abs(os.path.getmtime('firefly_runs/data/eu.csv.gz') - os.path.getmtime(root / 'shared' / 'eu.csv.gz')) < 1     # the age goes with it


def test_the_folder_s_own_table_comes_first_and_an_old_one_is_replaced(folders):
    enter, calls, root = folders
    enter('one')
    archive.catalog.refresh_one('url', 'eu')
    enter('two')
    os.makedirs('firefly_runs/data')
    pd.DataFrame({'name': [f'P{i} b' for i in range(60)], 'orbital_period': 7.0}).to_csv('firefly_runs/data/eu.csv.gz', index=False, compression='gzip')
    assert archive.catalog.refresh_one('url', 'eu') == ('current', '') and period() == 7       # a current one here is left
    old = time.time() - 40 * 86400
    os.utime('firefly_runs/data/eu.csv.gz', (old, old))
    assert archive.catalog.refresh_one('url', 'eu') == ('current', '') and period() == 1 and len(calls) == 1


def test_an_old_shared_table_is_downloaded_again_and_used_if_that_fails(folders):
    enter, calls, root = folders
    enter('one')
    archive.catalog.refresh_one('url', 'eu')
    old = time.time() - 40 * 86400
    os.utime(root / 'shared' / 'eu.csv.gz', (old, old))
    enter('two')
    assert archive.catalog.refresh_one('down', 'eu') == ('stale', 'TimeoutError') and period() == 1


def test_off_shares_nothing(folders, monkeypatch):
    enter, calls, root = folders
    monkeypatch.setenv('FIREFLY_CACHE', 'off')
    for name in ('one', 'two'):
        enter(name)
        assert archive.catalog.refresh_one('url', 'eu') == ('downloaded', '')
    assert len(calls) == 2 and not (root / 'shared').exists() and cache.usable_dir('ldtk', 'here') == 'here'


def test_the_ldtk_folder_is_the_shared_one_unless_it_cannot_be_made(tmp_path, monkeypatch):
    from firefly.retrieval import ldtk_cache, LDTK_CACHE
    monkeypatch.setenv('FIREFLY_CACHE', str(tmp_path / 'c'))
    assert ldtk_cache() == str(tmp_path / 'c' / 'ldtk') and os.path.isdir(ldtk_cache())
    (tmp_path / 'f').write_text('a file, so no folder can be made in it')
    monkeypatch.setenv('FIREFLY_CACHE', str(tmp_path / 'f'))
    assert ldtk_cache() == LDTK_CACHE


def test_the_default_is_dot_firefly_in_the_home_folder(tmp_path, monkeypatch):
    monkeypatch.delenv('FIREFLY_CACHE')
    monkeypatch.setenv('HOME', str(tmp_path))
    monkeypatch.setenv('USERPROFILE', str(tmp_path))         # what expanduser reads on Windows
    assert cache.shared_dir() == os.path.join(str(tmp_path), '.firefly')

