"""
The dry-run script (validation/scoreboard/dry_run.py): the reading of a stopped run and the comparison of two. The
pipeline itself is not run here (it needs MAST); it was run for WASP-39 b on 2026-12-13 and the result is in the PR.
"""
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'scoreboard' / 'dry_run.py'


@pytest.fixture(scope='module')
def dry():
    spec = importlib.util.spec_from_file_location('dry_run', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_run(root, planet='HAT-P-26 b', inc_width=17.7, extra_curve=False, log='Ephemeris from the data (3 of 4 curves)',
             flux=0.99, mode='folded'):
    """A run folder as the pipeline leaves it when it stops before TransitFit, from the real shape of its files."""
    folder = root / 'firefly_runs' / planet
    folder.mkdir(parents=True)
    pd.DataFrame([['P', 'gaussian', 4.2345, 0.0042, None], ['inc', 'gaussian', 88.6, inc_width, None],
                  ['rp', 'uniform', 0.05, 0.15, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(
        folder / f'{planet} Priors.csv', index=False)
    paths = []
    for i in range(3 + extra_curve):
        path = folder / f'c{i}.csv'
        pd.DataFrame({'Time': [1., 2., 3.], 'Flux': [1., flux - i / 1e4, 1.], 'Flux err': .001}).to_csv(path, index=False)
        paths.append(str(path))
    pd.DataFrame({'Path': paths, 'Telescope': 0, 'Filter': 0, 'Epochs': range(len(paths)), 'Detrending': 0}).to_csv(
        folder / 'data_paths.csv', index=False)
    (folder / 'fitting_mode.json').write_text(json.dumps({'requested': 'folded', 'used': mode}))
    return root, log


def state(dry, tmp_path, name, fit=None, column=None, **kwargs):
    root, log = make_run(tmp_path / name, **kwargs)
    if column is not None:          # route the curves to other detrending models
        path = root / 'firefly_runs' / 'HAT-P-26 b' / 'data_paths.csv'
        data = pd.read_csv(path)
        data['Detrending'] = column
        data.to_csv(path, index=False)
    out = dry.read_state('HAT-P-26 b', root, log, fit=fit)
    folder = tmp_path / 'dry' / name
    folder.mkdir(parents=True)
    (folder / 'dry.json').write_text(json.dumps(out))
    return tmp_path / 'dry'


def test_the_state_of_a_stopped_run(dry, tmp_path):
    root, log = make_run(tmp_path)
    s = dry.read_state('HAT-P-26 b', root, log)
    assert s['n_curves'] == 3 and s['n_points'] == 9 and s['filters'] == [0] and s['fitting_mode'] == 'folded'
    assert s['ephemeris_lines'] == ['Ephemeris from the data (3 of 4 curves)']
    assert [r[0] for r in s['priors']] == ['P', 'inc', 'rp']
    assert len(s['priors_hash']) == len(s['curves_hash']) == 40
    with pytest.raises(FileNotFoundError):
        dry.read_state('Other b', root, '')


def test_same_inputs_are_not_changed(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    b = state(dry, tmp_path / 'b', 'p')
    lines = dry.compare(a, b)
    assert lines == ['HAT-P-26 b: same inputs', '0 of 1 planets differ and need a refit.']


def test_a_changed_prior_is_named_with_its_old_and_new_values(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    b = state(dry, tmp_path / 'b', 'p', inc_width=3.0)
    lines = dry.compare(a, b)
    assert lines[0] == 'HAT-P-26 b: CHANGED'
    assert "inc: ['gaussian', '88.6', '17.7'] -> ['gaussian', '88.6', '3.0']" in lines[1]
    assert not any('P:' in l or 'rp' in l for l in lines)
    assert lines[-1] == '1 of 1 planets differ and need a refit.'


def test_a_changed_cut_or_mode_or_ephemeris_is_changed_too(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    lines = dry.compare(a, state(dry, tmp_path / 'b', 'p', extra_curve=True))
    assert lines[0].endswith('CHANGED') and any('3 curves / 9 points -> 4 / 12' in l for l in lines)
    lines = dry.compare(a, state(dry, tmp_path / 'c', 'p', log='No data ephemeris: too few curves'))
    assert any('ephemeris lines' in l for l in lines)


def test_a_filter_row_is_named_by_its_filter(dry):
    assert dry.row_name(['rp', 'uniform', '0.05', '0.15', '0']) == 'rp filter 0'
    assert dry.row_name(['inc', 'gaussian', '88', '3', float('nan')]) == 'inc'
    assert dry.row_name(['inc', 'gaussian', '88', '3', 'nan']) == 'inc'


def test_a_planet_in_one_folder_only_is_listed_as_changed(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    empty = tmp_path / 'empty'
    empty.mkdir()
    lines = dry.compare(a, empty)
    assert lines[0] == 'HAT-P-26 b: only in first folder' and lines[-1].startswith('1 of 1')


def test_a_curve_cut_differently_with_the_same_count_is_changed(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    lines = dry.compare(a, state(dry, tmp_path / 'b', 'p', flux=0.98))
    assert lines[0] == 'HAT-P-26 b: CHANGED' and 'the cut or the sampling changed' in lines[1]


def test_a_changed_fitting_mode_is_changed(dry, tmp_path):
    a = state(dry, tmp_path / 'a', 'p')
    lines = dry.compare(a, state(dry, tmp_path / 'b', 'p', mode='all'))
    assert lines[1] == '  fitting mode: folded -> all'


def test_the_digest_follows_the_contents_and_the_order(dry, tmp_path):
    one, two = tmp_path / 'one', tmp_path / 'two'
    one.write_text('a')
    two.write_text('b')
    assert dry.digest([one, two]) != dry.digest([two, one]) != dry.digest([one])
    assert dry.digest([one]) == dry.digest([one])


class Scan:
    """A stand-in for a custom detrending model that holds data (the WFC3 scan tables)."""

    def __init__(self, table):
        self.table = table


def test_a_curve_routed_to_another_model_is_changed(dry, tmp_path):
    # ADR 0032: the curves' hash cannot see which model a curve is given
    a = state(dry, tmp_path / 'a', 'p', column=1)
    lines = dry.compare(a, state(dry, tmp_path / 'b', 'p', column=0))
    assert lines[0] == 'HAT-P-26 b: CHANGED' and 'detrending column: [1, 1, 1] -> [0, 0, 0]' in lines[1]
    assert dry.compare(a, state(dry, tmp_path / 'c', 'p', column=1))[0].endswith('same inputs')


def test_the_models_their_limits_and_the_multiplier_are_compared(dry, tmp_path):
    models = [['nth order', 2], ['custom', Scan([1, 2]), 1, 2]]
    fit = dict(dry.describe_models(models, [[-1, 1], [-1, 1]]), ldtk_uncertainty_multiplier=10., error_scaling=True)
    a = state(dry, tmp_path / 'a', 'p', fit=fit)
    same = dict(dry.describe_models(models, [[-1, 1], [-1, 1]]), ldtk_uncertainty_multiplier=10., error_scaling=True)
    assert dry.compare(a, state(dry, tmp_path / 'b', 'p', fit=same))[0].endswith('same inputs')
    other = dict(fit, ldtk_uncertainty_multiplier=1.)
    assert 'ldtk_uncertainty_multiplier: 10.0 -> 1.0' in dry.compare(a, state(dry, tmp_path / 'c', 'p', fit=other))[1]
    wrong_table = dict(dry.describe_models([['nth order', 2], ['custom', Scan([1, 3]), 1, 2]],
                                           [[-1, 1], [-1, 1]]), ldtk_uncertainty_multiplier=10., error_scaling=True)
    lines = dry.compare(a, state(dry, tmp_path / 'd', 'p', fit=wrong_table))
    assert lines[0].endswith('CHANGED') and any(l.startswith('  models:') for l in lines)
    limits = dict(fit, limits=[[-1, 1], [-2, 2]])
    assert any(l.startswith('  limits:') for l in dry.compare(a, state(dry, tmp_path / 'e', 'p', fit=limits)))


def test_a_model_is_described_by_its_contents_not_by_the_module_of_its_class(dry):
    """ADR 0032 moved the WFC3 model between modules: that must not look like a change of the fit."""
    import types

    def make(module, table):
        cls = type('Scan', (), {'__module__': module})
        obj = cls()
        obj._table = table
        return obj
    import numpy as np
    one = dry.describe_models([['custom', make('firefly.hst', np.arange(4.).reshape(2, 2)), 1]], [[-1, 1]])
    two = dry.describe_models([['custom', make('firefly.missions.hst.systematics', np.arange(4.).reshape(2, 2)), 1]], [[-1, 1]])
    other = dry.describe_models([['custom', make('firefly.hst', np.arange(4.).reshape(2, 2) + 1), 1]], [[-1, 1]])
    assert one == two and one != other


def test_the_filter_bands_are_read_and_a_changed_band_is_a_change(dry, tmp_path):
    """ADR 0032: the dry run could not see the band of a filter, which is the one place the HST mission and the old
    external route reach TransitFit differently."""
    path = tmp_path / 'filters.csv'
    path.write_text('filter_idx,low_wl,high_wl\n0,/some/where/firefly_runs/data/Filters/TESS_filter.csv,\n1,1135.0,1158.0\n')
    rows = dry.read_filters(path)
    assert rows == [['0', 'TESS_filter.csv', ''], ['1', '1135.0', '1158.0']]      # the folder of a path is not a difference
    path.write_text('filter_idx,low_wl,high_wl\n0,/else/Filters/TESS_filter.csv,\n1,1100.0,1650.0\n')
    other = dry.read_filters(path)
    fit = dict(dry.describe_models([['nth order', 2]], [[-1, 1]]), filters=rows)
    a = state(dry, tmp_path / 'a', 'p', fit=fit)
    lines = dry.compare(a, state(dry, tmp_path / 'b', 'p', fit=dict(fit, filters=other)))
    assert lines[0].endswith('CHANGED') and any(l.startswith('  filters:') and '1135.0' in l and '1650.0' in l for l in lines)
    assert dry.compare(a, state(dry, tmp_path / 'c', 'p', fit=dict(fit, filters=[list(r) for r in rows])))[0].endswith('same inputs')


def test_the_stopped_fit_is_captured_with_its_models_bands_and_settings(dry, tmp_path):
    """The call stop() makes in the subprocess, with a stand-in retrieval: the filter file is part of what is captured."""
    from types import SimpleNamespace
    path = tmp_path / 'filters.csv'
    path.write_text('filter_idx,low_wl,high_wl\n0,1135.0,1158.0\n')
    retrieval = SimpleNamespace(detrending_models=lambda: ([['nth order', 2], ['custom', Scan([1])]], [[-1, 1], [-1, 1]]),
                                config=SimpleNamespace(ldtk_uncertainty_multiplier=10., error_scaling=True),
                                transitfit_options=lambda: dict(allow_ttv=False, error_scaling=True), fitting_mode=lambda: 'folded')
    got = dry.capture_fit(retrieval, path)
    assert got['filters'] == [['0', '1135.0', '1158.0']] and got['ldtk_uncertainty_multiplier'] == 10.
    assert got['transitfit_options'] == dict(allow_ttv=False, error_scaling=True) and got['fitting_mode_used'] == 'folded'
    assert got['error_scaling'] is True and got['limits'] == [[-1, 1], [-1, 1]] and len(got['models']) == 2
    tess = SimpleNamespace(config=SimpleNamespace(detrending_list=[['nth order', 2]], detrending_limits=[[-1000, 1000]],
                                                  ldtk_uncertainty_multiplier=None, error_scaling=None),
                      transitfit_options=lambda: dict(allow_ttv=False), fitting_mode=lambda: 'folded')
    assert dry.capture_fit(tess, path)['models'] == [['nth order', 2]]          # a TESS-only retrieval has no detrending_models


# --- the call at run_retrieval (ADR 0029, step 5) --------------------------------------------------------

def real_call(data_files, priors, filter_info, detrending_list=None, ldtk_uncertainty_multiplier=1.0, error_scaling=False, **rest):
    """Stands in for transitfit.run_retrieval."""


def test_the_call_is_bound_with_its_defaults_so_that_left_out_and_given_the_default_are_one_call(dry):
    code = Path('/code/snap')
    left_out = dry.describe_call(real_call, ('d.csv', 'p.csv', '/code/snap/f.csv'), {}, code)
    given = dry.describe_call(real_call, ('d.csv', 'p.csv'), dict(filter_info='/code/other/g.csv', ldtk_uncertainty_multiplier=1.0, error_scaling=False), code)
    assert left_out == given
    assert left_out['ldtk_uncertainty_multiplier'] == 1.0 and left_out['error_scaling'] is False


def test_an_option_given_as_none_or_changed_is_a_different_call(dry):
    code = Path('/code')
    base = dry.describe_call(real_call, ('d', 'p', 'f'), {}, code)
    for change in (dict(ldtk_uncertainty_multiplier=None), dict(error_scaling=True), dict(extra=1)):
        assert dry.describe_call(real_call, ('d', 'p', 'f'), change, code) != base


def test_the_call_does_not_depend_on_where_the_code_is_nor_on_how_a_value_is_held(dry):
    import numpy as np

    class Model:
        def __init__(self):
            self.x = np.arange(3.)

        def __call__(self):
            pass

    one = dry.describe_call(real_call, ('/a/code/firefly_runs/d.csv', 'p', 'f'), dict(detrending_list=[['custom', Model()]], extra=np.float64(2.0), more=np.array([1, 2])), Path('/a/code'))
    two = dry.describe_call(real_call, ('/b/other/firefly_runs/d.csv', 'p', 'f'), dict(detrending_list=[['custom', Model()]], extra=2.0, more=[1, 2]), Path('/b/other'))
    assert one == two and one['data_files'] == '<code>/firefly_runs/d.csv'
    changed = Model()
    changed.x = np.arange(4.)
    assert dry.describe_call(real_call, ('d', 'p', 'f'), dict(detrending_list=[['custom', changed]]), Path('/a')) != \
        dry.describe_call(real_call, ('d', 'p', 'f'), dict(detrending_list=[['custom', Model()]]), Path('/a'))


def test_a_changed_call_is_reported_by_the_comparison(dry, tmp_path):
    calls = [dry.describe_call(real_call, ('d', 'p', 'f'), dict(error_scaling=e), Path('/c')) for e in (False, True)]
    folders = []
    for i, call in enumerate(calls):
        root, log = make_run(tmp_path / f'run{i}')
        out = dry.read_state('HAT-P-26 b', root, log, call=call)
        folder = tmp_path / f'dry{i}' / 'x'
        folder.mkdir(parents=True)
        (folder / 'dry.json').write_text(json.dumps(out))
        folders.append(tmp_path / f'dry{i}')
    lines = dry.compare(*folders)
    assert any('run_retrieval error_scaling: False -> True' in line for line in lines) and lines[-1].startswith('1 of 1 planets differ')
    assert dry.compare(folders[0], folders[0])[-1].startswith('0 of 1 planets differ')


def test_the_fitting_mode_is_read_from_the_fit_when_no_file_says_it(dry, tmp_path):
    root, log = make_run(tmp_path)
    (root / 'firefly_runs' / 'HAT-P-26 b' / 'fitting_mode.json').unlink()
    assert dry.read_state('HAT-P-26 b', root, log)['fitting_mode'] is None
    assert dry.read_state('HAT-P-26 b', root, log, fit=dict(fitting_mode_used='all'))['fitting_mode'] == 'all'
