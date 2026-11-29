"""
Regression tests for the archive download helpers in firefly/_archive.py.

They need no network and no cached archives: the download function is replaced by a
recorder, so they only check which archive name each URL is paired with.
"""
import pandas as pd
import pytest

import firefly._archive as A


def _record(monkeypatch):
    """Replace the real downloader and return the list of (name, url) it receives."""
    calls = []
    monkeypatch.setattr(A, '_refresh_archive',
                        lambda link, name: calls.append((name, link)))
    return calls


def _by_name(calls):
    return {name: link for name, link in calls}


def test_download_archive_pairs_names_with_the_right_links(monkeypatch):
    # _download_archive used to pair 'eu' with the Kepler link and 'kep' with the EU link.
    calls = _record(monkeypatch)
    A._download_archive()
    links = _by_name(calls)
    assert 'exoplanet.eu' in links['eu']
    assert 'k2pandc' in links['kep']
    assert 'exoplanetarchive' in links['nasa']
    assert 'OpenExoplanetCatalogue' in links['oec']
    assert 'exoplanets.org' in links['org']


def test_threaded_download_pairs_names_with_the_right_links(monkeypatch):
    calls = _record(monkeypatch)
    A.download_archive_threaded_execute()
    links = _by_name(calls)
    assert 'exoplanet.eu' in links['eu']
    assert 'k2pandc' in links['kep']
    assert 'exoplanetarchive' in links['nasa']
    assert 'OpenExoplanetCatalogue' in links['oec']
    assert 'exoplanets.org' in links['org']


@pytest.mark.parametrize('run', ['_download_archive', 'download_archive_threaded_execute'])
def test_every_listed_archive_is_fetched_exactly_once(monkeypatch, run):
    # The threaded version listed six archives but looped over five.
    calls = _record(monkeypatch)
    getattr(A, run)()
    names = [name for name, _ in calls]
    assert len(names) == len(set(names)), 'an archive was fetched twice'
    assert set(names) == {'nasa', 'kep', 'eu', 'oec', 'org'}
    assert all(link for _, link in calls)


def test_tic_works_without_the_pipeline_having_loaded_the_archives(monkeypatch):
    # _tic read the module global exo_nasa, which only exists after _load_csv() has run,
    # so calling it on its own raised NameError.
    monkeypatch.delattr(A, 'exo_nasa', raising=False)
    loaded = []

    def fake_load_csv():
        loaded.append(True)
        A.exo_nasa = pd.DataFrame({'pl_name': ['WASP-39 b', 'WASP-43 b'],
                                   'tic_id': ['TIC 181949561', 'TIC 36734222']})

    monkeypatch.setattr(A, '_load_csv', fake_load_csv)
    assert A._tic('WASP-39 b') == 'TIC 181949561'
    assert loaded == [True]
    # a second call must reuse the loaded table instead of reloading
    assert A._tic('WASP-43 b') == 'TIC 36734222'
    assert loaded == [True]
