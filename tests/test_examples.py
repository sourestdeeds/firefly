"""
The scripts in examples/, without running any fit or touching the network: they compile,
call firefly() and reduce_hst() with arguments those functions have, start in a work directory
outside the repository, and their external-curves entry is a valid one.
"""
import ast
import inspect
import os
import runpy
import sys
from pathlib import Path

import pytest

import firefly
import firefly.archive
from firefly.missions.external import ExternalMission

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
SCRIPTS = sorted(EXAMPLES.glob('0*.py'))
CALLED = ('firefly', 'reduce_hst', 'priors', 'mast', 'oc', 'oc_fold')


def test_every_example_is_here():
    assert [p.name[:2] for p in SCRIPTS] == ['01', '02', '03', '04', '05', '06', '07', '08']


@pytest.mark.parametrize('path', SCRIPTS, ids=lambda p: p.name)
def test_the_script_calls_only_arguments_that_exist(path):
    tree = ast.parse(path.read_text())
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Name) and n.func.id in CALLED]
    assert any(c.func.id in ('firefly', 'reduce_hst') for c in calls)
    for call in calls:
        signature = inspect.signature(getattr(firefly, call.func.id))
        names = {k.arg for k in call.keywords if k.arg}
        assert names <= set(signature.parameters), (path.name, names - set(signature.parameters))
        assert len(call.args) <= len(signature.parameters)


@pytest.mark.parametrize('path', SCRIPTS, ids=lambda p: p.name)
def test_nothing_heavy_is_imported_before_the_work_directory_is_set(path):
    """numpy has to come after the BLAS thread variables, and a run needs the main guard."""
    tree = ast.parse(path.read_text())
    top = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]
    modules = {(n.module if isinstance(n, ast.ImportFrom) else n.names[0].name).split('.')[0]
               for n in top}
    assert not modules & {'numpy', 'pandas', 'firefly', 'scipy', 'transitfit'}
    guards = [n for n in tree.body if isinstance(n, ast.If) and 'main' in ast.dump(n.test)]
    assert guards and guards[0].body[0].value.func.id == 'start'


@pytest.fixture
def recorded(monkeypatch, tmp_path):
    """Replace the entry points with recorders; run in a work directory under tmp_path."""
    import json
    calls = []
    folder = tmp_path / 'hst'
    folder.mkdir()
    (folder / 'visits.csv').write_text('Time,Flux,Flux_err,ScanDirection,Visit\n')
    entry = dict(path='visits.csv', format='csv', time_system='BJD_TDB', systematics='wfc3',
                 name='wfc3', filter=[1100., 1650.],
                 columns=dict(time='Time', flux='Flux', error='Flux_err', epoch='Visit',
                              scan='ScanDirection'))
    (folder / 'external_curves.json').write_text(json.dumps([entry]))     # what reduce_hst writes
    for name in CALLED:
        monkeypatch.setattr(firefly, name, lambda *a, _n=name, **k: calls.append((_n, a, k)) or
                            (str(folder / 'external_curves.json') if _n == 'reduce_hst'
                             else f'{_n}-result'))
    monkeypatch.setattr(firefly.archive, 'ARCHIVE_FIRST_TIMEOUT', 1e9)
    monkeypatch.setenv('FIREFLY_EXAMPLES', str(tmp_path / 'work'))
    monkeypatch.setenv('IRACLIS_PYTHON', '/envs/iraclis/bin/python')
    monkeypatch.syspath_prepend(str(EXAMPLES))
    monkeypatch.chdir(tmp_path)
    monkeypatch.delitem(sys.modules, '_setup', raising=False)
    return calls


@pytest.mark.parametrize('path', SCRIPTS, ids=lambda p: p.name)
def test_the_script_runs_in_its_own_directory_and_calls_firefly(path, recorded, tmp_path):
    runpy.run_path(str(path), run_name='__main__')
    work = Path(os.getcwd())
    assert work.parent == (tmp_path / 'work').resolve() and work.name == path.stem
    assert firefly.archive.ARCHIVE_FIRST_TIMEOUT == 5
    assert all(os.environ[v] == '1' for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'))
    fits = [c for c in recorded if c[0] == 'firefly']
    assert len(fits) == 1 and isinstance(fits[0][1][0], str)


def test_a_work_directory_inside_the_repository_is_refused(recorded, monkeypatch, tmp_path):
    # `recorded` stubs the entry points: if the guard broke, no real fit may start
    repo = EXAMPLES.parent
    monkeypatch.setenv('FIREFLY_EXAMPLES', str(tmp_path / 'inside'))
    import _setup
    monkeypatch.setattr(_setup, 'REPO', tmp_path.resolve())     # the 'repository' is tmp_path
    monkeypatch.delitem(sys.modules, '_setup')
    monkeypatch.setitem(sys.modules, '_setup', _setup)
    with pytest.raises(SystemExit, match='inside the repository'):
        runpy.run_path(str(EXAMPLES / '01_tess.py'), run_name='__main__')
    assert not (tmp_path / 'inside').exists() and recorded == []


def test_the_external_example_gives_a_valid_entry_for_the_file_it_ships(recorded):
    runpy.run_path(str(EXAMPLES / '05_external_ground.py'), run_name='__main__')
    (_, _, kwargs), = [c for c in recorded if c[0] == 'firefly']
    entries = kwargs['external_curves']
    assert Path(entries[0]['path']).is_file() and kwargs['mission'] == 'external'
    mission = ExternalMission('HAT-P-26 b', 'unused', entries)
    assert mission.entries[0]['detrended'] is True


def test_the_hst_example_fits_what_reduce_hst_returns_and_needs_the_interpreter(
        recorded, monkeypatch):
    runpy.run_path(str(EXAMPLES / '06_hst_wfc3.py'), run_name='__main__')
    (_, reduce_args, reduce_kwargs), (_, fit_args, fit_kwargs) = recorded
    assert reduce_args == ('wasp43b', '/envs/iraclis/bin/python')
    assert reduce_kwargs['visits'] == ['iccz30', 'iccz31', 'iccz32']
    assert fit_kwargs['external_curves'].endswith('hst/external_curves.json')
    monkeypatch.delenv('IRACLIS_PYTHON')
    monkeypatch.setattr(sys, 'argv', ['06_hst_wfc3.py'])
    monkeypatch.delitem(sys.modules, '_setup', raising=False)
    with pytest.raises(SystemExit, match='Iraclis interpreter'):
        runpy.run_path(str(EXAMPLES / '06_hst_wfc3.py'), run_name='__main__')


def test_the_spearnet_example_ships_its_data(recorded):
    runpy.run_path(str(EXAMPLES / '07_spearnet.py'), run_name='__main__')
    (_, args, kwargs), = [c for c in recorded if c[0] == 'firefly']
    entries = kwargs['external_curves']
    assert Path(entries[0]['path']).is_file()
    assert ExternalMission('HAT-P-26 b', 'unused', entries).entries[0]['detrended'] is True
    assert [c[2].get('archive') for c in recorded if c[0] == 'priors'] == ['spearnet', 'nasa']


def test_the_all_mission_example_joins_hst_to_the_other_data(recorded, tmp_path):
    """reduce_hst's json holds paths relative to itself, so the example has to resolve them
    (load_entries) before it adds the ground entry; a plain concatenation of the raw dicts
    would point at files that are not there."""
    folder = tmp_path / 'hst'
    runpy.run_path(str(EXAMPLES / '08_every_mission.py'), run_name='__main__')
    (_, _, kwargs), = [c for c in recorded if c[0] == 'firefly']
    assert kwargs['mission'] == ['tess', 'jwst', 'external'] and 'fit_ttv' not in kwargs
    ground, hst = kwargs['external_curves']
    assert Path(ground['path']).is_file() and Path(hst['path']).is_file()
    assert hst['path'] == str(folder / 'visits.csv') and hst['systematics'] == 'wfc3'
    # the configuration accepts the whole fit, and inflates the limb darkening for HST
    from firefly.config import FitConfig
    cfg = FitConfig(mission=kwargs['mission'], external_curves=kwargs['external_curves'])
    cfg.resolve()
    assert cfg.has_wfc3() and cfg.ldtk_uncertainty_multiplier == 10.
