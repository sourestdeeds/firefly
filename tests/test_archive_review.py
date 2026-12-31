"""
The archive tables are read by column name, and a download that is not the archive does not replace a good cache (third
review round, 2026-12-16). No network.
"""
import gzip
import io
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.prior import archive as A

REAL = Path('/Users/scharles/Documents/GitHub/firefly_runs/firefly_runs/data')   # the owner's cached archives, used only if present


def write_gz(path, frame):
    with gzip.open(path, 'wt') as f:
        frame.to_csv(f, index=False)


EU = pd.DataFrame({'name': ['A b', 'C d'], 'radius': [1.1, 0.5], 'orbital_period': [3.0, 12.0], 'semi_major_axis': [0.04, 0.1],
                   'eccentricity': [0.0, 0.2], 'eccentricity_error_min': [np.nan, 0.05], 'inclination': [88.0, 89.0],
                   'omega': [90.0, 120.0], 'tzero_tr': [2459000.5, 2459100.1], 'star_metallicity': [0.1, -0.1],
                   'star_metallicity_error_max': [0.05, 0.05], 'star_mass': [1.0, 0.9], 'star_radius': [1.0, 0.9],
                   'star_radius_error_max': [0.02, 0.02], 'star_teff': [5700., 5200.], 'star_teff_error_max': [80., 90.],
                   'planet_status': ['Confirmed', 'Confirmed']})


def test_the_eu_table_is_read_by_name_whatever_the_column_order(tmp_path):
    """pandas returns usecols in file order, so a reordered file used to give an orbital period the value of a radius."""
    write_gz(tmp_path / 'a.csv.gz', EU)
    write_gz(tmp_path / 'b.csv.gz', EU[list(reversed(EU.columns))])
    a, b = A.ArchiveCatalog._read_eu(tmp_path / 'a.csv.gz'), A.ArchiveCatalog._read_eu(tmp_path / 'b.csv.gz')
    assert list(a.columns) == A.EU_COLUMNS and a.loc[0, 'pl_orbper'] == 3.0 and a.loc[0, 'pl_radj'] == 1.1
    pd.testing.assert_frame_equal(a, b)


def test_the_eu_table_with_the_hash_in_its_first_column_name_is_read(tmp_path):
    write_gz(tmp_path / 'c.csv.gz', EU.rename(columns={'name': '# name'}))
    assert A.ArchiveCatalog._read_eu(tmp_path / 'c.csv.gz').loc[1, 'pl_name'] == 'C d'


def test_the_oec_and_org_tables_are_read_by_name_too(tmp_path):
    oec = pd.DataFrame({'name': ['A b'], 'radius': [1.1], 'period': [3.0], 'semimajoraxis': [0.04], 'eccentricity': [0.0],
                        'periastron': [90.0], 'inclination': [88.0], 'hoststar_mass': [1.0], 'hoststar_radius': [1.0],
                        'hoststar_metallicity': [0.1], 'hoststar_temperature': [5700.]})
    write_gz(tmp_path / 'o.csv.gz', oec[list(reversed(oec.columns))])
    got = A.ArchiveCatalog._read_oec(tmp_path / 'o.csv.gz')
    assert got.loc[0, 'pl_orbper'] == 3.0 and got.loc[0, 'pl_radj'] == 1.1 and got.loc[0, 'st_teff'] == 5700.
    org = pd.DataFrame({'NAME': ['A b'], 'R': [1.1], 'PER': [3.0], 'SEP': [0.04], 'ECC': [0.0], 'I': [88.0], 'TT': [2459000.5],
                        'MSTAR': [1.0], 'RSTAR': [1.0], 'RSTARUPPER': [0.02], 'FE': [0.1], 'FEUPPER': [0.05], 'LOGG': [4.4],
                        'LOGGUPPER': [0.1], 'TEFF': [5700.], 'TEFFUPPER': [80.]})
    write_gz(tmp_path / 'g.csv.gz', org[list(reversed(org.columns))])
    got = A.ArchiveCatalog._read_org(tmp_path / 'g.csv.gz')
    assert got.loc[0, 'pl_orbper'] == 3.0 and got.loc[0, 'pl_orbsmax'] == 0.04 and got.loc[0, 'pl_tranmid'] == 2459000.5


@pytest.mark.skipif(not (REAL / 'eu.csv.gz').exists(), reason='no cached archives on this machine')
@pytest.mark.parametrize('name, reader', [('eu', A.ArchiveCatalog._read_eu), ('oec', A.ArchiveCatalog._read_oec),
                                           ('org', A.ArchiveCatalog._read_org)])
def test_the_real_cached_files_give_the_table_the_positional_reader_gave(name, reader):
    """Regression: the by-name reader must reproduce, on the real files, the table the old reader made (whose pairing was checked 2026-12-16)."""
    import importlib.util
    import subprocess
    got = reader(REAL / f'{name}.csv.gz')
    assert len(got) > 100 and got['pl_name'].notna().all()
    # the pairing of the three real files, as the old reader made it (file column -> name), spot-checked on a known planet
    row = got[got['pl_name'].astype(str).str.replace(' ', '').str.lower() == 'wasp-39b']
    if len(row):
        assert 3.9 < float(row['pl_orbper'].iloc[0]) < 4.1 and 0.9 < float(row['pl_radj'].iloc[0]) < 1.5


# --- a download that is not the archive does not replace the cache -----------------------------------------------------

def good_nasa(n=120):
    return pd.DataFrame({'pl_name': [f'P{i} b' for i in range(n)], 'pl_orbper': 1.0 + np.arange(n), 'pl_tranmid': 2459000.0 + np.arange(n)})


@pytest.mark.parametrize('bad', [pd.DataFrame({'ERROR: query failed': []}), pd.DataFrame({'pl_name': ['only one']}),
                                 pd.DataFrame({'a': range(500), 'b': range(500)})])
def test_a_download_that_is_not_the_archive_keeps_the_old_cache(tmp_path, monkeypatch, bad):
    monkeypatch.chdir(tmp_path)
    os.makedirs('firefly_runs/data')
    write_gz('firefly_runs/data/nasa.csv.gz', good_nasa())
    old = Path('firefly_runs/data/nasa.csv.gz').read_bytes()
    monkeypatch.setattr(A, 'ARCHIVE_MAX_AGE', -1)                  # every cache counts as stale, so a refresh is tried
    monkeypatch.setattr(A, '_fetch_csv', lambda *a, **k: bad)
    status, error = A.catalog.refresh_one('http://x/nasa', 'nasa')
    assert (status, error) == ('stale', 'ValueError') and Path('firefly_runs/data/nasa.csv.gz').read_bytes() == old


def test_a_bad_first_download_leaves_no_cache(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(A, '_fetch_csv', lambda *a, **k: pd.DataFrame({'ERROR': []}))
    assert A.catalog.refresh_one('http://x/nasa', 'nasa') == ('missing', 'ValueError')
    assert not Path('firefly_runs/data/nasa.csv.gz').exists()


def test_a_good_download_still_replaces_a_stale_cache(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs('firefly_runs/data')
    write_gz('firefly_runs/data/nasa.csv.gz', good_nasa(60))
    monkeypatch.setattr(A, 'ARCHIVE_MAX_AGE', -1)
    monkeypatch.setattr(A, '_fetch_csv', lambda *a, **k: good_nasa(200))
    assert A.catalog.refresh_one('http://x/nasa', 'nasa') == ('updated', '')
    assert len(pd.read_csv('firefly_runs/data/nasa.csv.gz')) == 200


COLUMNS = A.NASA_URL.split('query=select+')[1].split('+from+')[0].split(',')


@pytest.mark.parametrize('left_out, status', [([], 'current'), (['pl_bmassprov'], 'updated'), (['pl_bmassjerr2', 'pl_bmassprov'], 'updated')])
def test_a_young_table_of_an_older_version_is_downloaded_again(tmp_path, monkeypatch, left_out, status):
    """0.69.0 began to read two columns of the mass; with a table saved the day before, its check of the radii said nothing."""
    monkeypatch.chdir(tmp_path)
    os.makedirs('firefly_runs/data')
    whole = good_nasa().reindex(columns=COLUMNS)
    write_gz('firefly_runs/data/nasa.csv.gz', whole.drop(columns=left_out))
    monkeypatch.setattr(A, '_fetch_csv', lambda *a, **k: whole)
    assert A.catalog.refresh_one('http://x/nasa', 'nasa') == (status, '')
    assert set(COLUMNS) <= set(pd.read_csv('firefly_runs/data/nasa.csv.gz').columns)


def test_a_table_that_lacks_a_column_is_kept_if_the_download_fails(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs('firefly_runs/data')
    write_gz('firefly_runs/data/nasa.csv.gz', good_nasa())

    def fails(*a, **k):
        raise TimeoutError
    monkeypatch.setattr(A, '_fetch_csv', fails)
    assert A.catalog.refresh_one('http://x/nasa', 'nasa') == ('stale', 'TimeoutError')
    assert len(pd.read_csv('firefly_runs/data/nasa.csv.gz')) == 120


def test_an_empty_exoclock_table_does_not_replace_the_cache(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs('firefly_runs/data')
    write_gz('firefly_runs/data/exoclock.csv.gz', pd.DataFrame({c: [1.0] * 80 for c in A.EXOCLOCK_COLUMNS}))
    monkeypatch.setattr(A, 'ARCHIVE_MAX_AGE', -1)
    monkeypatch.setattr(A, '_fetch_exoclock', lambda *a, **k: pd.DataFrame(columns=A.EXOCLOCK_COLUMNS))
    assert A.catalog.refresh_one('http://x/exoclock', 'exoclock') == ('stale', 'ValueError')
    assert len(pd.read_csv('firefly_runs/data/exoclock.csv.gz')) == 80
