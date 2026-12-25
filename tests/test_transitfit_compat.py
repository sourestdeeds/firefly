"""
Checks the contract between Firefly and TransitFit. Run this after changing the
pinned TransitFit commit in pyproject.toml. No network is needed.

The keyword arguments are read from Firefly's own source, so the test follows
Firefly's calls without a second list to keep in step. The last test runs a small
real retrieval on a synthetic transit and checks the files and columns that
Firefly reads back. It takes a minute or two.
"""
import ast
import inspect
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import firefly
from firefly import transitfit
from firefly.transitfit import calculate_logg, run_retrieval, split_lightcurve_file
from firefly.transitfit.lightcurve import LightCurve
from firefly.transitfit.plotting import quick_plot

CALLABLES = {
    'run_retrieval': run_retrieval,
    'split_lightcurve_file': split_lightcurve_file,
    'calculate_logg': calculate_logg,
    'LightCurve': LightCurve,
    'quick_plot': quick_plot,
}


def _firefly_calls():
    """(file, line, name, number of positional args, keyword names) per call."""
    package = Path(firefly.__file__).parent
    for path in sorted(p for p in package.rglob('*.py') if package / 'transitfit' not in p.parents):         # Firefly's own files, not the copy of TransitFit
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                    and node.func.id in CALLABLES):
                yield (path.name, node.lineno, node.func.id, len(node.args),
                       [k.arg for k in node.keywords if k.arg])


def _pipeline_options():
    """Keyword names each pipeline adds to run_retrieval via transitfit_options()."""
    tree = ast.parse((Path(firefly.__file__).parent / 'retrieval' / '__init__.py').read_text())
    return [[k.arg for call in ast.walk(f) if isinstance(call, ast.Call)
             and getattr(call.func, 'id', '') == 'dict' for k in call.keywords]
            for f in ast.walk(tree)
            if isinstance(f, ast.FunctionDef) and f.name == 'transitfit_options']


def test_pipeline_specific_options_exist_in_run_retrieval():
    options = _pipeline_options()
    assert sum(map(bool, options)) == 1, 'expected the options of the one pipeline (TESS alone gives the first dict, the rest the second)'
    for names in options:
        inspect.signature(run_retrieval).bind_partial(**dict.fromkeys(names))


def test_every_firefly_call_fits_the_transitfit_signature():
    calls = list(_firefly_calls())
    assert {c[2] for c in calls} == set(CALLABLES), 'call scan missed something'
    for filename, line, name, n_args, keywords in calls:
        try:
            inspect.signature(CALLABLES[name]).bind(
                *[None] * n_args, **dict.fromkeys(keywords))
        except TypeError as e:
            pytest.fail(f'{filename}:{line} {name}: {e}')


def test_installed_transitfit_is_not_the_unmaintained_pypi_release():
    assert int(transitfit.__version__.split('.')[0]) >= 4


TRUE = dict(P=3.0, t0=2459000.0, a_au=0.05, rp=0.1, inc=88.0)
R_SUN_PER_AU = 215.032


def _write_inputs(root, detrending=(0, 0)):
    batman = pytest.importorskip('batman')
    rng = np.random.default_rng(1)
    paths = []
    for i, filt in enumerate([0, 1]):
        t0 = TRUE['t0'] + i * TRUE['P']
        time = np.linspace(t0 - 0.2, t0 + 0.2, 300)
        m = batman.TransitParams()
        m.t0, m.per, m.rp = t0, TRUE['P'], TRUE['rp']
        m.a, m.inc = TRUE['a_au'] * R_SUN_PER_AU, TRUE['inc']
        m.ecc, m.w, m.u, m.limb_dark = 0, 90, [0.3, 0.2], 'quadratic'
        flux = batman.TransitModel(m, time).light_curve(m)
        flux = flux + rng.normal(0, 5e-4, time.size)
        path = root / f'curve{i}.csv'
        pd.DataFrame({'Time': time, 'Flux': flux, 'Flux_err': 5e-4}
                     ).to_csv(path, index=False)
        paths.append([str(path), 0, filt, i, detrending[i]])
    pd.DataFrame(paths, columns=['Path', 'Telescope', 'Filter', 'Epochs',
                                 'Detrending']
                 ).to_csv(root / 'data.csv', index=False)
    # Same layout as PriorBuilder and Retrieval.adapt_priors write
    pd.DataFrame([
        ['P', 'fixed', TRUE['P'], '', ''],
        ['t0', 'gaussian', TRUE['t0'], 7e-3, ''],
        ['a', 'gaussian', TRUE['a_au'], TRUE['a_au'] * 0.2, ''],
        ['inc', 'gaussian', TRUE['inc'], 2.0, ''],
        ['w', 'fixed', 90, '', ''],
        ['ecc', 'fixed', 0, '', ''],
        ['rp', 'uniform', 0.05, 0.15, 0],
        ['rp', 'uniform', 0.05, 0.15, 1],
    ], columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']
    ).to_csv(root / 'priors.csv', index=False)
    pd.DataFrame([[0, 600, 1000], [1, 1000, 2800]],
                 columns=['filter_idx', 'low_wl', 'high_wl']
                 ).to_csv(root / 'filters.csv', index=False)


@pytest.mark.slow
def test_retrieval_writes_the_outputs_firefly_reads(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _write_inputs(tmp_path)
    np.random.seed(1)
    run_retrieval(
        'data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01),
        fitting_mode='folded', ld_fit_method='independent',
        detrending_list=[['nth order', 1]], detrending_limits=[[-1, 1]],
        normalise=True, detrend=True, error_scaling=True,
        error_scaling_limits=[1e-7, 1e-2], nlive=100, walks=25, slices=5,
        dynesty_sample='rslice', results_output_folder='out',
        final_lightcurve_folder='curves', plot_folder='plots', plot=True)

    results = pd.read_csv('out/Complete_results.csv', index_col='Parameter')
    for key in ['P', 't0', 'a/AU', 'a/r*', 'inc', 'ecc', 'w', 'rp/r*',
                'q0', 'q1', 'u0', 'u1']:
        assert key in results.index, key
    assert {'Best', 'Error', 'Filter'} <= set(results.columns)

    # Loose limits: this catches unit and conversion mistakes, not precision
    assert float(results.loc['a/AU', 'Best']) == pytest.approx(TRUE['a_au'], rel=0.1)
    assert float(results.loc['a/r*', 'Best']) == pytest.approx(
        TRUE['a_au'] * R_SUN_PER_AU, rel=0.1)
    depths = results.loc[['rp/r*'], 'Best'].astype(float)
    assert len(depths) == 2
    assert np.allclose(depths, TRUE['rp'], rtol=0.05)

    for filt in [0, 1]:
        files = list(Path('curves').glob(f't0_f{filt}_e*_detrended.csv'))
        assert files, f'no detrended curve for filter {filt}'
        assert {'Time', 'Phase', 'Normalised flux', 'Flux uncertainty',
                'Best fit curve'} <= set(pd.read_csv(files[0]).columns)
        assert Path(f'plots/folded_curves/with_errorbars/filter_{filt}.png').exists()


@pytest.mark.slow
def test_a_curve_can_be_left_undetrended_next_to_a_detrended_one(tmp_path, monkeypatch):
    """The 'off' model that external curves use: one limits entry per model."""
    monkeypatch.chdir(tmp_path)
    _write_inputs(tmp_path, detrending=(0, 1))          # the second curve: 'off'
    np.random.seed(1)
    run_retrieval(
        'data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01),
        fitting_mode='folded', ld_fit_method='independent',
        detrending_list=[['nth order', 1], ['off']],
        detrending_limits=[[-1, 1], [-1, 1]],
        normalise=True, detrend=True, error_scaling=True,
        error_scaling_limits=[1e-7, 1e-2], nlive=100, walks=25, slices=5,
        dynesty_sample='rslice', results_output_folder='out',
        final_lightcurve_folder='curves', plot_folder='plots', plot=True)
    results = pd.read_csv('out/Complete_results.csv')
    detrending = results[results['Parameter'].str.match(r'^d\d')]
    # coefficients exist for epoch 0 (detrended) and none for epoch 1 ('off')
    assert set(detrending['Epoch'].astype(int)) == {0}
    assert (results['Parameter'] == 'norm').sum() == 2        # both are still normalised
