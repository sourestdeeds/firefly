"""
Regression tests for the archive download helpers in firefly/archive.py.

They need no network and no cached archives: the download function is replaced by a
recorder, so they only check which archive name each URL is paired with.
"""
import pandas as pd

import firefly.prior.archive as A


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
    assert sorted(names) == ['eu', 'exoclock', 'kep', 'nasa', 'oec']      # exoplanets.org is not refreshed (ADR 0024)
    links = _by_name(calls)
    assert 'exoplanet.eu' in links['eu']
    assert 'k2pandc' in links['kep']
    assert 'exoplanetarchive' in links['nasa']
    assert 'OpenExoplanetCatalogue' in links['oec']
    assert 'pl_orbeccenlim' in links['nasa'] and 'pl_orbeccenerr2' in links['nasa']
    assert 'exoclock.space' in links['exoclock']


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


def test_the_summary_is_one_line_and_silent_when_everything_is_current():
    assert A.archive_summary({'eu': ('current', ''), 'nasa': ('current', '')}) == ''
    line = A.archive_summary({'nasa': ('current', ''), 'oec': ('current', ''), 'eu': ('missing', 'TimeoutError'),
                              'kep': ('missing', 'TimeoutError'), 'org': ('updated', '')})
    assert line == ('Archives: ORG updated; EU unavailable, continuing without it (TimeoutError); '
                    'KEP unavailable, continuing without it (TimeoutError); NASA, OEC current.')
    assert '\n' not in line
    stale = A.archive_summary({'eu': ('stale', 'ReadTimeout'), 'nasa': ('downloaded', '')})
    assert 'NASA downloaded' in stale and 'EU update failed, using the old copy (ReadTimeout)' in stale


def test_refresh_prints_the_summary_once_after_every_download(monkeypatch, capsys):
    outcomes = {'nasa': ('current', ''), 'kep': ('missing', 'TimeoutError'), 'eu': ('missing', 'TimeoutError'),
                'oec': ('current', ''), 'org': ('current', ''), 'exoclock': ('current', '')}
    monkeypatch.setattr(A.catalog, 'refresh_one', lambda link, name: outcomes[name])
    A.catalog.refresh()
    out = capsys.readouterr().out
    assert out.count('\n') == 1 and out.startswith('Archives: ') and out.count('TimeoutError') == 2


def test_nothing_is_printed_when_a_cache_is_current(monkeypatch, capsys):
    monkeypatch.setattr(A.catalog, 'refresh_one', lambda link, name: ('current', ''))
    A.catalog.refresh()
    assert capsys.readouterr().out == ''


def test_the_common_columns_are_added_without_the_pandas_concat_warning():
    """FutureWarning: 'The behavior of DataFrame concatenation with empty or all-NA entries is deprecated'."""
    import warnings
    import pandas as pd
    df = pd.DataFrame({'pl_name': ['a b', 'c d'], 'x': [1.0, 2.0]}, index=[5, 9])
    blank = pd.DataFrame(columns=['pl_name', 'pl_orbper', 'x'])
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        out = A.with_columns_of(df, blank)
    assert list(out.columns) == ['pl_name', 'x', 'pl_orbper'] and list(out.index) == [0, 1]
    assert out['x'].tolist() == [1.0, 2.0] and out['pl_orbper'].isna().all()
    assert out['x'].dtype == object and type(out['x'].iloc[0]) is float      # as concat gave: plain numbers
    tagged = A.ArchiveCatalog._tag(df, blank, 'EU')
    assert tagged['archive'].tolist() == ['EU', 'EU']


def test_exoplanets_org_is_downloaded_only_when_asked_for_and_says_it_is_frozen(monkeypatch, capsys, tmp_path):
    monkeypatch.chdir(tmp_path)
    calls = []
    monkeypatch.setattr(A.catalog, 'refresh_one', lambda link, name: calls.append(name) or ('downloaded', ''))
    monkeypatch.setattr(A.catalog, '_org_ready', False)
    A.catalog.refresh()
    assert 'org' not in calls
    monkeypatch.setattr(A.catalog, 'nasa', None)
    A.catalog.ensure_org()
    A.catalog.ensure_org()                          # once per session
    assert calls.count('org') == 1
    out = capsys.readouterr().out
    assert out.count('20 June 2019') == 1 and "archive='org' or 'all'" in out


def test_an_org_download_that_fails_says_so_and_keeps_going(monkeypatch, capsys, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(A.catalog, 'refresh_one', lambda link, name: ('stale', 'TimeoutError'))
    monkeypatch.setattr(A.catalog, '_org_ready', False)
    monkeypatch.setattr(A.catalog, 'nasa', None)
    A.catalog.ensure_org()
    assert 'TimeoutError' in capsys.readouterr().out
