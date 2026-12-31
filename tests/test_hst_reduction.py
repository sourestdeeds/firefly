"""
Finding and reducing HST visits (ADR 0012): the parts that do not need Iraclis, and the in-process run of Iraclis against a stand-in.
The MAST table is the real one for programme 13467, G141 exposures (WASP-43 b and others).
"""
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.missions import hst_reduction
from firefly.missions.targets import Star
from firefly.missions.hst_reduction import (MAX_ORBITS, cache_folder, check_download, choose_files, dedicated, export_light_curve,
                                   parameters_text, read_visits, reduce_visits, run_iraclis, select_visits)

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

def test_only_the_g141_spectra_and_the_direct_images_are_chosen():
    headers = {'icczn_raw.fits': 'G141', 'icczn_flt.fits': 'G141', 'icczm_flt.fits': 'F126N',
               'icczm_raw.fits': 'F126N', 'hst_13467_x_flt.fits': 'G141', 'hst_13467_y_flt.fits': 'F126N'}
    assert choose_files(headers) == ['icczm_flt.fits', 'icczn_raw.fits']


def write_visit(folder, visit, upper=16500., start=0.):
    pd.DataFrame(dict(Time=2456605.2 + start + np.arange(3.), Flux=1e6, Flux_err=1e3,
                      ScanDirection=[1, -1, 1])).to_csv(folder / f'{visit}.csv', index=False)
    (folder / f'{visit}.json').write_text(json.dumps(dict(lower=11000., upper=upper,
                                                             parameters=hst_reduction.parameters_hash())))


def test_the_reduced_visits_are_read_in_the_order_asked_with_their_band_in_nm(tmp_path):
    write_visit(tmp_path, 'iccz30')
    write_visit(tmp_path, 'iccz31', start=6.)
    first, second = read_visits(str(tmp_path), ['iccz31', 'iccz30'])
    assert [first['visit'], second['visit']] == ['iccz31', 'iccz30']
    assert first['band'] == (1100., 1650.) and list(first['data'].columns) == ['Time', 'Flux', 'Flux_err', 'ScanDirection']
    assert first['data'].Time.iloc[0] > second['data'].Time.iloc[0]


def test_visits_reduced_in_different_bands_are_not_read_together(tmp_path):
    write_visit(tmp_path, 'a')
    write_visit(tmp_path, 'b', upper=16000.)
    with pytest.raises(ValueError, match='different bands'):
        read_visits(str(tmp_path), ['a', 'b'])


def test_only_dedicated_transit_visits_are_chosen_automatically(mast):
    """ADR 0032: the two eight-orbit phase-curve visits of programme 13467 are selected by select_visits and left
    out here, with the reason, and the three four-orbit transit visits stay."""
    kept, left = select_visits(wasp43(mast), T0, P, T14)
    assert {v['visit']: v['orbits'] for v in kept} == {'iccza7': 8, 'iccza9': 8, 'iccz30': 4, 'iccz31': 4, 'iccz32': 4}
    short, left_out = dedicated(kept, left)
    assert sorted(v['visit'] for v in short) == ['iccz30', 'iccz31', 'iccz32']
    reasons = dict(left_out)
    assert '8 orbits, so not a dedicated transit visit' in reasons['iccza7'] and 'hst_visits' in reasons['iccza9']
    assert set(reasons) == set(EXPECTED_LEFT_OUT) | {'iccza7', 'iccza9'}
    assert MAX_ORBITS == 5 and dedicated(kept, left, limit=8)[0] == kept       # the limit is the rule


def test_a_named_visit_is_not_tested_against_the_orbit_limit(monkeypatch):
    """The override: find_visits with visits= keeps a long visit, since the user named it."""
    import sys
    import types
    table = pd.read_csv(FIX / 'mast_13467_g141.csv')
    table = table[table.target_name == 'WASP-43']

    class Result:
        def __len__(self):
            return len(table)

        def to_pandas(self):
            return table

    class Builder:
        t0, P, t14, exoplanet = T0, P, T14, 'WASP-43 b'

        def __init__(self, *a, **k):
            pass

        def match_name(self):
            pass

        def build(self):
            pass

    monkeypatch.setitem(sys.modules, 'astroquery.mast', types.SimpleNamespace(
        Observations=types.SimpleNamespace(query_criteria=lambda **k: Result())))
    monkeypatch.setattr('firefly.prior.builder.PriorBuilder', Builder)
    monkeypatch.setattr(hst_reduction, 'host_star', lambda name: Star('WASP-43'))          # by name: the fixture has no positions
    _, auto, _ = hst_reduction.find_visits('wasp43b')
    _, named, _ = hst_reduction.find_visits('wasp43b', visits=['iccza7', 'iccz30'])
    assert [v['visit'] for v in auto] == ['iccz30', 'iccz31', 'iccz32']
    assert [v['visit'] for v in named] == ['iccza7', 'iccz30']


def test_the_cache_is_outside_any_run_folder_and_keyed_by_the_iraclis_version(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(hst_reduction, 'iraclis_version', lambda: '1.5.4')
    a = cache_folder('WASP-43 b')
    assert a == str(tmp_path.resolve() / 'firefly_runs' / 'data' / 'hst' / 'WASP-43_b' / 'iraclis-1.5.4')
    monkeypatch.setattr(hst_reduction, 'iraclis_version', lambda: '1.6.0')
    assert cache_folder('WASP-43 b') != a and cache_folder('WASP-43 b').endswith('iraclis-1.6.0')
    assert '/firefly_runs/WASP-43 b/' not in a                       # the run folder is zipped and may be deleted


def test_the_iraclis_version_is_asked_of_the_installed_package(monkeypatch):
    from importlib import metadata
    monkeypatch.setattr(metadata, 'version', lambda name: (_ for _ in ()).throw(metadata.PackageNotFoundError(name)))
    with pytest.raises(ImportError, match='pip install iraclis'):
        hst_reduction.iraclis_version()


def test_a_second_run_downloads_and_reduces_nothing(tmp_path, monkeypatch, capsys):
    """ADR 0032 criterion 3: the cache. A first run downloads and reduces both visits; the second does neither."""
    calls = []
    kept = [dict(visit='iccz30', exposures=3), dict(visit='iccz31', exposures=3)]
    monkeypatch.setattr(hst_reduction, 'find_visits', lambda *a, **k: ('WASP-43 b', kept, {'iccz30': '13467', 'iccz31': '13467'}))
    monkeypatch.setattr(hst_reduction, 'download_visit', lambda w, v, p: calls.append(('download', v)) or 3)
    monkeypatch.setattr(hst_reduction, 'check_download', lambda w, v, n: calls.append(('check', v)))
    monkeypatch.setattr(hst_reduction, 'run_iraclis', lambda w, v: (calls.append(('iraclis', v)), write_visit(Path(w), v)))
    first = reduce_visits('wasp43b', folder=str(tmp_path / 'cache'))
    assert first[:3] == ('WASP-43 b', str((tmp_path / 'cache').resolve()), ['iccz30', 'iccz31'])
    assert [c for c in calls if c[0] == 'iraclis'] == [('iraclis', 'iccz30'), ('iraclis', 'iccz31')]
    calls.clear()
    reduce_visits('wasp43b', folder=str(tmp_path / 'cache'))
    assert calls == [] and capsys.readouterr().out.count('already reduced') == 2
    (tmp_path / 'cache' / 'iccz31.csv').unlink()                  # one visit lost: only that one is redone
    reduce_visits('wasp43b', folder=str(tmp_path / 'cache'))
    assert [c[0] for c in calls] == ['download', 'check', 'iraclis'] and {c[1] for c in calls} == {'iccz31'}


def test_no_visit_with_a_whole_transit_is_an_error_before_any_download(tmp_path, monkeypatch):
    monkeypatch.setattr(hst_reduction, 'find_visits', lambda *a, **k: ('WASP-43 b', [], {}))
    monkeypatch.setattr(hst_reduction, 'download_visit', lambda *a: pytest.fail('downloaded'))
    with pytest.raises(ValueError, match='holds a whole transit'):
        reduce_visits('wasp43b', folder=str(tmp_path))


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


def fake_iraclis(monkeypatch, write=True, fail=False):
    """A stand-in for the iraclis module: process_visit writes the extracted light curve like Iraclis does."""
    calls = []

    class Module:
        @staticmethod
        def process_visit(parameters_file=None):
            import matplotlib.pyplot as plt
            calls.append((parameters_file, os.getcwd(), plt.get_backend()))
            print('Iraclis 1.5.4')                        # Iraclis prints a lot: it must go to the log
            if fail:
                raise RuntimeError('no calibration files')
            if write:
                folder = Path('visit_iccz30') / 'results'
                folder.mkdir(parents=True)
                time = 2456605.2 + 0.0016 * np.arange(6)
                data = dict(bjd_tdb_array=time, spectrum_direction_array=np.array([1., -1] * 3),
                            white=dict(flux=1e6 + np.arange(6.), error=np.full(6, 700.),
                                       lower_wavelength=11000., upper_wavelength=16500.), bin_01=dict(flux=np.zeros(6)))
                with open(folder / 'extracted_light_curves.pickle', 'wb') as f:
                    pickle.dump(data, f)
    monkeypatch.setitem(sys.modules, 'iraclis', Module)
    return calls


def test_the_run_reduces_in_process_in_the_work_directory_and_writes_the_curve(tmp_path, monkeypatch, capsys):
    calls = fake_iraclis(monkeypatch)
    work = tmp_path / 'WASP-43 b HST'                      # a space: only the relative folder reaches Iraclis
    work.mkdir()
    import matplotlib.pyplot as plt
    plt.switch_backend('svg')                                # pyplot is already loaded, as it is in a Firefly run
    here = os.getcwd()
    run_iraclis(str(work), 'iccz30')
    (params, cwd, backend), = calls
    assert params == 'params_iccz30.txt' and Path(cwd).resolve() == work.resolve() and backend.lower() == 'agg'
    assert os.getcwd() == here and plt.get_backend().lower() == 'svg'          # both put back
    assert (work / 'params_iccz30.txt').read_text().split()[1] == 'visit_iccz30'
    assert 'Iraclis 1.5.4' in (work / 'iraclis_iccz30.log').read_text() and capsys.readouterr().out == ''
    out = pd.read_csv(work / 'iccz30.csv')
    assert list(out.columns) == ['Time', 'Flux', 'Flux_err', 'ScanDirection']
    assert (out['Time'] == 2456605.2 + 0.0016 * np.arange(6)).all()           # exact: written with repr
    assert out['ScanDirection'].tolist() == [1, -1, 1, -1, 1, -1]
    assert json.loads((work / 'iccz30.json').read_text()) == dict(lower=11000., upper=16500.,
                                                                  parameters=hst_reduction.parameters_hash())


def test_a_failing_reduction_names_its_log_and_restores_the_directory(tmp_path, monkeypatch):
    fake_iraclis(monkeypatch, fail=True)
    here = os.getcwd()
    with pytest.raises(ValueError, match='RuntimeError: no calibration files.*iraclis_iccz30.log'):
        run_iraclis(str(tmp_path), 'iccz30')
    assert os.getcwd() == here


def test_a_reduction_that_wrote_nothing_is_reported(tmp_path, monkeypatch):
    fake_iraclis(monkeypatch, write=False)
    with pytest.raises(ValueError, match='FileNotFoundError'):
        run_iraclis(str(tmp_path), 'iccz30')


def test_arrays_of_different_lengths_are_refused(tmp_path):
    folder = tmp_path / 'visit_x' / 'results'
    folder.mkdir(parents=True)
    data = dict(bjd_tdb_array=np.arange(3.), spectrum_direction_array=np.ones(2),
                white=dict(flux=np.ones(3), error=np.ones(3), lower_wavelength=1., upper_wavelength=2.))
    with open(folder / 'extracted_light_curves.pickle', 'wb') as f:
        pickle.dump(data, f)
    with pytest.raises(ValueError, match='differ in length'):
        export_light_curve(str(tmp_path / 'visit_x'), str(tmp_path / 'v.csv'), str(tmp_path / 'v.json'))


def test_without_iraclis_the_message_says_to_install_it(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, 'iraclis', None)           # an import of it fails
    with pytest.raises(ValueError, match='pip install iraclis'):
        run_iraclis(str(tmp_path), 'iccz30')


def test_a_visit_is_reduced_only_when_both_files_are_there_and_the_parameters_match(tmp_path):
    """Advisor review 2026-12-15: a csv without its json (an interruption) was 'already reduced' for ever, and a changed
    Iraclis parameter file reused the old reduction."""
    unit = dict(visit='iccz30')
    red = hst_reduction.IraclisReduction('wasp43b')
    assert not red.is_reduced(str(tmp_path), unit)                                  # nothing
    write_visit(tmp_path, 'iccz30')
    assert red.is_reduced(str(tmp_path), unit)                                      # both, current parameters
    (tmp_path / 'iccz30.json').unlink()
    assert not red.is_reduced(str(tmp_path), unit)                                  # the csv alone
    write_visit(tmp_path, 'iccz30')
    (tmp_path / 'iccz30.json').write_text(json.dumps(dict(lower=11000., upper=16500., parameters='0000000000')))
    assert not red.is_reduced(str(tmp_path), unit)                                  # made with other settings
    (tmp_path / 'iccz30.json').write_text(json.dumps(dict(lower=11000., upper=16500.)))
    assert not red.is_reduced(str(tmp_path), unit)                                  # made before the settings were recorded
    (tmp_path / 'iccz30.json').write_text('{not json')
    assert not red.is_reduced(str(tmp_path), unit)                                  # a damaged json


def test_an_interrupted_export_leaves_a_visit_that_is_not_reduced(tmp_path, monkeypatch):
    folder = tmp_path / 'visit_iccz30' / 'results'
    folder.mkdir(parents=True)
    white = dict(flux=np.ones(3), error=np.ones(3), lower_wavelength=11000., upper_wavelength=16500.)
    with open(folder / 'extracted_light_curves.pickle', 'wb') as f:
        pickle.dump(dict(white=white, bjd_tdb_array=2456605.2 + np.arange(3.), spectrum_direction_array=np.array([1, -1, 1])), f)
    real = os.replace

    def interrupted(src, dst):
        if str(dst).endswith('.json'):
            raise KeyboardInterrupt
        return real(src, dst)
    monkeypatch.setattr(os, 'replace', interrupted)
    with pytest.raises(KeyboardInterrupt):
        export_light_curve(str(tmp_path / 'visit_iccz30'), str(tmp_path / 'iccz30.csv'), str(tmp_path / 'iccz30.json'))
    assert not hst_reduction.IraclisReduction('wasp43b').is_reduced(str(tmp_path), dict(visit='iccz30'))
    monkeypatch.setattr(os, 'replace', real)
    export_light_curve(str(tmp_path / 'visit_iccz30'), str(tmp_path / 'iccz30.csv'), str(tmp_path / 'iccz30.json'))
    assert hst_reduction.IraclisReduction('wasp43b').is_reduced(str(tmp_path), dict(visit='iccz30'))
    assert not list(tmp_path.glob('*.part'))                                       # nothing left under a temporary name
