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
ONE_FIT = [p for p in SCRIPTS if p.name[:2] not in ('11', '12')]         # 11 is a queue, 12 goes without firefly()
CALLED = ('firefly', 'reduce_hst', 'priors', 'mast', 'oc', 'oc_fold')


def test_every_example_is_here():
    assert [p.name[:2] for p in SCRIPTS] == ['01', '02', '03', '04', '05', '06', '07', '08', '09', '10', '11', '12']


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
    assert q.folder == os.path.join('firefly_runs', 'queue', 'tess') and Path(os.getcwd()) == (tmp_path / 'work' / '11_tess_queue').resolve()


def test_the_stages_by_hand_reach_transitfit_with_files_it_can_read(monkeypatch, tmp_path, capsys):
    """Every stage of 12 but the download and the fit itself, on a sector made here, with the planet as the archive has it."""
    import batman
    import numpy as np
    from firefly import transitfit

    from firefly.missions import TessMission
    from firefly.plotting import density
    from firefly.prior import builder
    t0, P, t14 = 2458545., 0.8134, 70.

    def priors(planet, save, **settings):
        inspect.signature(builder.priors).bind(planet, save=save, **settings)
        pd.DataFrame([['P', 'gaussian', P, 8e-4, None], ['t0', 'gaussian', t0, 7e-3, None], ['a', 'gaussian', 0.0142, 0.0028, None], ['inc', 'gaussian', 82.6, 16.5, None], ['w', 'fixed', 90, None, None],
                      ['ecc', 'fixed', 0, None, None], ['rp', 'uniform', 0.08, 0.24, 0]], columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(f'firefly_runs/{planet}/{planet} Priors.csv', index=False)
        return (4400., 220.), (-.05, .17), (0.6, 0.03), (4.65, .23), t0, P, t14, 'the printed table', 1., 2., 3., 4.

    def fetch(self, filters):
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = t0 + 0.002, P, 0.159, 5.09, 82.6, 0., 90., [0.4, 0.2], 'quadratic'
        t = t0 - 1 + np.arange(0, 14, 2 / 1440)
        flux = 6000 * (batman.TransitModel(p, t).light_curve(p) + np.random.default_rng(1).normal(0, 1e-3, len(t)))
        os.makedirs('sector', exist_ok=True)
        pd.DataFrame({'Time': t, 'Flux': flux, 'Flux err': 6.}).to_csv('sector/tess.csv', index=False)
        yield filters.add('TESS', 600, 1000, 'TESS', self), 'sector/tess.csv'
    given = []

    def run_retrieval(data, priors, filters, **settings):
        inspect.signature(transitfit_signature).bind(data, priors, filters, **settings)
        given.append((pd.read_csv(data), pd.read_csv(priors).set_index('Parameter'), pd.read_csv(filters), settings))
        os.makedirs(settings['results_output_folder'], exist_ok=True)
        pd.DataFrame([['P', P, 1e-6], ['a/r*', 4.9, 0.1], ['norm', 1., 0.1]], columns=['Parameter', 'Best', 'Error']).to_csv(f"{settings['results_output_folder']}/Complete_results.csv", index=False)
    transitfit_signature, drawn = transitfit.run_retrieval, []
    monkeypatch.setattr(firefly, 'priors', priors)
    monkeypatch.setattr(firefly.prior.archive.catalog, 'load', lambda: None)
    monkeypatch.setattr(TessMission, 'fetch', fetch)
    monkeypatch.setattr(transitfit, 'run_retrieval', run_retrieval)
    monkeypatch.setattr(density, 'density_scatter', lambda *a: drawn.append(a))
    monkeypatch.setattr(firefly.prior.archive, 'ARCHIVE_FIRST_TIMEOUT', 1e9)
    monkeypatch.setenv('FIREFLY_EXAMPLES', str(tmp_path / 'work'))
    monkeypatch.syspath_prepend(str(EXAMPLES))
    monkeypatch.chdir(tmp_path)
    monkeypatch.delitem(sys.modules, '_setup', raising=False)
    runpy.run_path(str(EXAMPLES / '12_by_hand.py'), run_name='__main__')
    (data, table, filters, settings), = given
    assert len(data) == 8 and all(os.path.exists(p) for p in data.Path) and data.Epochs.tolist() == list(range(8)) and len(filters) == 1
    late = (float(table.Input_A['t0']) - t0 - 0.002) / P                                       # the prior on t0 is that of the transits, which are 0.002 d late
    assert abs(late - round(late)) * P < 5e-4 and float(table.Input_B['P']) < 1e-4 and table.Input_B['inc'] == 16.5
    assert settings['detrending_limits'][0][1] == pytest.approx(1000 / 6000, rel=0.02) and settings['host_r'] == (0.6, 0.03)
    assert drawn == [('WASP-43 b', 8, P, 120)] and 'an S/N of' in capsys.readouterr().out
