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
import types
from pathlib import Path

import pandas as pd
import pytest

import firefly
import firefly.prior.archive
from firefly.missions.external import ExternalMission

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
SCRIPTS = sorted(EXAMPLES.glob('[0-9][0-9]_*.py'))
ONE_FIT = [p for p in SCRIPTS if p.name[:2] != '11']         # 11 is a queue
CALLED = ('firefly', 'reduce_hst', 'priors', 'mast', 'oc', 'oc_fold')


def test_every_example_is_here():
    assert [p.name[:2] for p in SCRIPTS] == ['01', '02', '03', '04', '05', '06', '07', '08', '09', '10', '11']


@pytest.mark.parametrize('path', ONE_FIT, ids=lambda p: p.name)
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
    calls = []
    for name in CALLED:
        monkeypatch.setattr(firefly, name, lambda *a, _n=name, **k: calls.append((_n, a, k)) or f'{_n}-result')
    monkeypatch.setattr(firefly.prior.archive, 'ARCHIVE_FIRST_TIMEOUT', 1e9)
    monkeypatch.setenv('FIREFLY_EXAMPLES', str(tmp_path / 'work'))
    monkeypatch.syspath_prepend(str(EXAMPLES))
    monkeypatch.chdir(tmp_path)
    monkeypatch.delitem(sys.modules, '_setup', raising=False)
    return calls


@pytest.mark.parametrize('path', ONE_FIT, ids=lambda p: p.name)
def test_the_script_runs_in_its_own_directory_and_calls_firefly(path, recorded, tmp_path):
    runpy.run_path(str(path), run_name='__main__')
    work = Path(os.getcwd())
    assert work.parent == (tmp_path / 'work').resolve() and work.name == path.stem
    assert firefly.prior.archive.ARCHIVE_FIRST_TIMEOUT == 5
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


def test_the_hst_example_fits_the_hst_mission_on_the_three_visits_of_the_papers(recorded):
    runpy.run_path(str(EXAMPLES / '06_hst_wfc3.py'), run_name='__main__')
    (name, args, kwargs), = recorded
    assert name == 'firefly' and args == ('wasp43b',)
    assert kwargs['mission'] == 'hst' and kwargs['hst_visits'] == ['iccz30', 'iccz31', 'iccz32']
    from firefly.config import FitConfig
    cfg = FitConfig(mission=kwargs['mission'], hst_visits=kwargs['hst_visits'])
    cfg.resolve()
    assert cfg.ldtk_uncertainty_multiplier == 10.


def test_the_all_mission_example_names_hst_and_gives_external_only_the_ground_curves(recorded):
    runpy.run_path(str(EXAMPLES / '07_every_mission.py'), run_name='__main__')
    (_, _, kwargs), = [c for c in recorded if c[0] == 'firefly']
    assert kwargs['mission'] == ['tess', 'jwst', 'hst', 'external'] and 'fit_ttv' not in kwargs
    ground, = kwargs['external_curves']
    assert Path(ground['path']).is_file() and 'systematics' not in ground
    # the configuration accepts the whole fit, and inflates the limb darkening for HST
    from firefly.config import FitConfig
    cfg = FitConfig(mission=kwargs['mission'], external_curves=kwargs['external_curves'])
    cfg.resolve()
    assert cfg.ldtk_uncertainty_multiplier == 10.
    ExternalMission('HAT-P-26 b', 'unused', kwargs['external_curves'])


@pytest.mark.parametrize('given, expected', [([], None), (['3'], 3)])
def test_the_queue_example_adds_the_listed_planets_that_the_archive_still_has_with_no_settings(given, expected, recorded, monkeypatch, tmp_path):
    listed = list(firefly.tess('nasa')[0])
    gone = listed[1]                        # the archive's closest name is that of another planet
    monkeypatch.setattr(firefly.prior.archive, 'catalog', types.SimpleNamespace(load=lambda: None, search=lambda p: (('2M0437 b', 86) if p == gone else (p, 100), [])))
    seen = []

    def run(queue):
        seen.append(queue)
        return pd.DataFrame(columns=['planet', 'state', 'verdict', 'Rp/R*', 'a/R*', 'minutes'])
    monkeypatch.setattr(firefly.Queue, 'run', run)            # the class the script gets: a test that reloads planet_queue leaves another one in the module
    path = EXAMPLES / '11_tess_queue.py'
    monkeypatch.setattr(sys, 'argv', [str(path), *given])
    runpy.run_path(str(path), run_name='__main__')
    q, = seen
    assert q.jobs == [(p, {}) for p in listed if p != gone][:expected] and len(q.jobs) == (expected or 540) and q.share
    assert q.folder == os.path.join('firefly', 'queue', 'tess') and Path(os.getcwd()) == (tmp_path / 'work' / '11_tess_queue').resolve()
