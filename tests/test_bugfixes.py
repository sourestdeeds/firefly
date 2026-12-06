"""
One test per fault found during the rewrite (docs/adr/0002). No network.
"""
import shutil
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
import pytest

from firefly import archive, oc_fold, priors
from firefly.archive import ArchiveCatalog
from firefly.config import FitConfig
from firefly.curves import CurveSet
from firefly.prior_builder import PriorBuilder
from firefly.results import FitResults
from firefly.retrieval import MultiRetrieval, TessRetrieval
from firefly.runner import FireflyRun

FIXTURES = Path(__file__).parent / 'parity' / 'fixtures'


@pytest.fixture
def run_folder(tmp_path, monkeypatch):
    """An empty run folder with small cached archives and a fresh catalog."""
    monkeypatch.chdir(tmp_path)
    shutil.copytree(FIXTURES, tmp_path / 'firefly/data', copy_function=shutil.copyfile)
    monkeypatch.setattr(archive, 'catalog', ArchiveCatalog())
    monkeypatch.setattr(archive, '_fetch_csv',
                        lambda *a: pytest.fail('tried to download'))
    return tmp_path


@pytest.mark.parametrize('name, which', [('WASP-18 b', 'spearnet'),
                                         ('WASP-39 b', 'all')])
def test_priors_work_for_every_archive_choice(run_folder, name, which):
    archive.catalog.load()
    result = priors(name, archive=which, user=False)
    t0, P = result[4], result[5]
    assert np.isfinite(float(P)) and np.isfinite(float(t0))


def test_priors_loads_the_archives_itself(run_folder):
    assert priors('WASP-39 b', archive='nasa', user=False)[5] == pytest.approx(4.055, abs=0.001)


def test_unknown_archive_is_a_clear_error(run_folder):
    archive.catalog.load()
    with pytest.raises(ValueError, match='Unknown archive'):
        PriorBuilder('WASP-39 b', archive='oec').select()


def _results_csv(path, t0_rows):
    rows = [(n, 0.1, 0.01) for n in ['P', 'q0', 'q1', 'u0', 'u1', 'a/AU', 'a/r*',
                                     'rp/r*', 'inc']]
    rows += [('ecc', 0, '-'), ('w', 90, '-')]
    rows += [('t0', 2458000.0 + i, 0.001) for i in range(t0_rows)]
    pd.DataFrame(rows, columns=['Parameter', 'Best', 'Error']).to_csv(path, index=False)


@pytest.mark.parametrize('n', [1, 3])
def test_ttv_results_use_the_first_t0(tmp_path, n):
    _results_csv(tmp_path / 'r.csv', n)
    results = FitResults(tmp_path / 'r.csv', fit_ttv=True)
    assert float(results.t0) == 2458000.0 and results.t0err == 0.001


def test_oc_fold_runs(run_folder):
    e = np.arange(12)
    Path('firefly/X b').mkdir()
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': e,
                  'Best': 2458000 + 1e-3 * np.sin(e), 'Error': 2e-4 + 1e-5 * e}
                 ).to_csv('firefly/X b/r.csv', index=False)
    for i in e:
        pd.DataFrame({'Time': [2458000 + 6.0 * i]}).to_csv(f'firefly/X b/{i}.csv')
    pd.DataFrame({'Path': [f'firefly/X b/{i}.csv' for i in e], 'Epochs': e}
                 ).to_csv('firefly/X b/data_paths.csv', index=False)
    result = oc_fold(2458000, 1e-4, 3.0, file='firefly/X b/r.csv', exoplanet='X b')
    assert len(result) == 5
    # residuals and errors in the same units
    expected = np.mean((1e-3 * np.sin(e) / (2e-4 + 1e-5 * e)) ** 2)
    assert result[0] == pytest.approx(expected, rel=1e-4)


def test_short_term_oc_failure_still_writes_the_ttv_summary(run_folder, monkeypatch):
    from firefly import retrieval

    def fake_oc_fold(*a, longterm=True, **k):
        if not longterm:
            raise ValueError('too few points')    # so no short-term figure either
        Path('firefly/WASP-18 b/WASP-18 b o-c longterm.jpg').write_bytes(b'x')
        return 1, 2, 3, 4, 5

    monkeypatch.setattr(retrieval, 'oc_fold', fake_oc_fold)
    run = TessRetrieval('WASP-18 b', FitConfig(fit_ttv=True))
    Path(run.exo_folder).mkdir()
    Path('firefly/plots/oc').mkdir(parents=True)
    results = type('R', (), dict(P=1, Perr=0, t0=2, t0err=0, a=1, aerr=0, rp=1,
                                 rperr=0, inc=1, incerr=0, ecc=0, eccerr=0, w=90,
                                 werr=0))()
    run.summarise_ttv(results, {})
    assert not Path(run.exo_folder, 'ttv_traceback.txt').exists()
    table = pd.read_csv('firefly/data/spear_ttv.csv')
    assert table.faplong[0] == 4
    assert table.isna()[['red_chi2', 'fap', 'o-c_period']].all(axis=None)


def test_a_period_without_uncertainty_is_fixed(run_folder):
    archive.catalog.load()
    archive.catalog.nasa['pl_orbpererr1'] = np.nan
    pr = pd.DataFrame({'Parameter': ['P', 't0'], 'Distribution': ['gaussian'] * 2,
                       'Input_A': [4.0, 1.0], 'Input_B': [0.004, 0.007]})
    MultiRetrieval('WASP-39 b', FitConfig(mission='jwst'))._constrain_period(pr)
    assert pr.Distribution[0] == 'fixed' and pr.Input_B[0] == ''
    assert pr.Input_B[1] == 0.007


def test_no_transits_stops_before_the_fit(run_folder, monkeypatch):
    from firefly import retrieval
    monkeypatch.setattr(retrieval.TessMission, 'download', lambda self: ([], []))
    run = TessRetrieval('WASP-39 b', FitConfig())
    run.t0, run.P, run.t14 = 1.0, 1.0, 1.0
    with pytest.raises(RuntimeError, match='No transits'):
        run.prepare_curves()


def test_the_plot_setting_is_not_overwritten_by_quick_plots(run_folder, monkeypatch):
    from firefly import retrieval
    seen = {}
    monkeypatch.setattr(retrieval, 'run_retrieval', lambda *a, **k: seen.update(k))
    monkeypatch.setattr(retrieval, 'quick_plot', lambda *a, **k: None)
    pd.DataFrame({'Time': [1.0], 'Flux': [1.0], 'Flux_err': [0.1]}).to_csv('c.csv')
    run = TessRetrieval('WASP-39 b', FitConfig(plot=True))
    run.host_T = run.host_logg = run.host_z = run.host_r = (1, 1)
    curves = CurveSet(1, 1, 1, 1, 1)
    curves.curves = [('c.csv', 0)]
    run.quick_plots(curves)
    run.fit('filters.csv')
    assert seen['plot'] is True


def test_a_failure_before_the_run_folder_exists_records_the_real_error(run_folder, capsys):
    import zipfile

    class Broken:
        def run(self):
            raise ValueError('the real problem')

    run = FireflyRun('WASP-39 b', FitConfig())
    run.pipeline = lambda: Broken()
    run.run()
    [archive_path] = Path('firefly/Exception').glob('*.zip')
    with zipfile.ZipFile(archive_path) as z:
        assert 'the real problem' in z.read('WASP-39 b/traceback.txt').decode()


@pytest.mark.parametrize('name', ['oec', 'org'])
def test_a_missing_optional_archive_loads_empty(run_folder, monkeypatch, name):
    monkeypatch.setattr(archive.ArchiveCatalog, 'refresh', lambda self: None)
    Path(f'firefly/data/{name}.csv.gz').unlink()
    archive.catalog.load()
    assert getattr(archive.catalog, name).empty


def test_gen_tess_refuses_an_archive_without_tic_ids(run_folder):
    with pytest.raises(ValueError, match='nasa'):
        archive.catalog.generate_tess(archive='eu')


def test_spearnet_duration_uses_a_radius_not_a_radius_ratio(run_folder):
    """pl_radj in the SPEARNET table is Rp/R*; the duration estimate needs Rjup."""
    archive.catalog.load()
    b = PriorBuilder('WASP-18 b', archive='spearnet')
    b.select()
    b.read_values()
    k = b.rp                                    # Rp/R*, about 0.1
    assert k < 0.5
    # (Rp + Rs) / (pi a) x P with Rp = k Rs, in minutes
    expected = (1 + k) * b.rs * 6.957e8 / (np.pi * b.a * 1.495978707e11) \
        * b.P * 24 * 60
    assert b.t14 == pytest.approx(expected, rel=1e-3)


def test_a_transient_mast_error_is_retried(monkeypatch):
    from firefly.missions import tess
    calls = []

    def flaky(**kwargs):
        calls.append(kwargs)
        if len(calls) < 3:
            raise RuntimeError('500')
        return 'table'

    monkeypatch.setattr(tess.obs, 'query_criteria', flaky)
    monkeypatch.setattr(tess.time, 'sleep', lambda s: None)
    mission = tess.TessMission('WASP-18 b', 'firefly/WASP-18 b', tic_id='1')
    assert mission._query() == 'table' and len(calls) == 3

    def broken(**kwargs):
        raise RuntimeError('500')

    monkeypatch.setattr(tess.obs, 'query_criteria', broken)
    with pytest.raises(RuntimeError):
        mission._query()


def test_a_planet_without_a_tic_id_still_gets_priors(run_folder):
    archive.catalog.load()
    archive.catalog.nasa['tic_id'] = None
    result = priors('WASP-39 b', archive='nasa', user=False)
    assert np.isfinite(float(result[5]))

