"""
Regression tests for the archive download helpers in firefly/archive.py.

They need no network and no cached archives: the download function is replaced by a
recorder, so they only check which archive name each URL is paired with.
"""
import pandas as pd

import firefly.archive as A


def _record(monkeypatch):
    """Replace the real downloader and return the list of (name, url) it receives."""
    calls = []
    monkeypatch.setattr(A.catalog, 'refresh_one',
                        lambda link, name: calls.append((name, link)))
    return calls


def _by_name(calls):
    return {name: link for name, link in calls}


def test_refresh_pairs_names_with_the_right_links_once_each(monkeypatch):
    # The old functions once paired 'eu' with the Kepler link and 'kep' with the EU
    # link, and listed six archives but looped over five.
    calls = _record(monkeypatch)
    A.catalog.refresh()
    names = [name for name, _ in calls]
    assert sorted(names) == ['eu', 'kep', 'nasa', 'oec', 'org']
    links = _by_name(calls)
    assert 'exoplanet.eu' in links['eu']
    assert 'k2pandc' in links['kep']
    assert 'exoplanetarchive' in links['nasa']
    assert 'OpenExoplanetCatalogue' in links['oec']
    assert 'exoplanets.org' in links['org']


def test_tic_works_without_the_pipeline_having_loaded_the_archives(monkeypatch):
    # _tic once needed the archives to have been loaded already, so calling it on
    # its own raised NameError.
    monkeypatch.setattr(A.catalog, 'nasa', None)
    loaded = []

    def fake_load_csv():
        loaded.append(True)
        A.catalog.nasa = pd.DataFrame({'pl_name': ['WASP-39 b', 'WASP-43 b'],
                                   'tic_id': ['TIC 181949561', 'TIC 36734222']})

    monkeypatch.setattr(A.catalog, 'load', fake_load_csv)
    assert A.catalog.tic('WASP-39 b') == 'TIC 181949561'
    assert loaded == [True]
    # a second call must reuse the loaded table instead of reloading
    assert A.catalog.tic('WASP-43 b') == 'TIC 36734222'
    assert loaded == [True]
