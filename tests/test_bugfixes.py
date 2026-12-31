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

from firefly import oc_fold, priors
from firefly.prior import archive
from firefly.prior.archive import ArchiveCatalog
from firefly.config import FitConfig
from firefly.curves import CurveSet
from firefly.prior.builder import PriorBuilder
from firefly.results import FitResults
from firefly.retrieval import Retrieval
from firefly.runner import FireflyRun

FIXTURES = Path(__file__).parent / 'fixtures' / 'archives'


@pytest.fixture
def run_folder(tmp_path, monkeypatch):
    """An empty run folder with small cached archives and a fresh catalog."""
    monkeypatch.chdir(tmp_path)
    shutil.copytree(FIXTURES, tmp_path / 'firefly_runs/data', copy_function=shutil.copyfile)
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
    Path('firefly_runs/X b').mkdir()
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': e,
                  'Best': 2458000 + 1e-3 * np.sin(e), 'Error': 2e-4 + 1e-5 * e}
                 ).to_csv('firefly_runs/X b/r.csv', index=False)
    for i in e:
        pd.DataFrame({'Time': [2458000 + 6.0 * i]}).to_csv(f'firefly_runs/X b/{i}.csv')
    pd.DataFrame({'Path': [f'firefly_runs/X b/{i}.csv' for i in e], 'Epochs': e}
                 ).to_csv('firefly_runs/X b/data_paths.csv', index=False)
    result = oc_fold(2458000, 1e-4, 3.0, file='firefly_runs/X b/r.csv', exoplanet='X b')
    assert len(result) == 5
    # residuals and errors in the same units
    expected = np.mean((1e-3 * np.sin(e) / (2e-4 + 1e-5 * e)) ** 2)
    assert result[0] == pytest.approx(expected, rel=1e-4)


def test_short_term_oc_failure_still_writes_the_ttv_summary(run_folder, monkeypatch):
    from firefly import retrieval

    def fake_oc_fold(*a, longterm=True, **k):
        if not longterm:
            raise ValueError('too few points')    # so no short-term figure either
        Path('firefly_runs/WASP-18 b/WASP-18 b o-c longterm.jpg').write_bytes(b'x')
        return 1, 2, 3, 4, 5

    monkeypatch.setattr(retrieval.output, 'oc_fold', fake_oc_fold)
    run = Retrieval('WASP-18 b', FitConfig(fit_ttv=True))
    Path(run.exo_folder).mkdir()
    Path('firefly_runs/plots/oc').mkdir(parents=True)
    results = type('R', (), dict(P=1, Perr=0, t0=2, t0err=0, a=1, aerr=0, rp=1,
                                 rperr=0, inc=1, incerr=0, ecc=0, eccerr=0, w=90,
                                 werr=0))()
    run.summarise_ttv(results, {})
    assert not Path(run.exo_folder, 'ttv_traceback.txt').exists()
    table = pd.read_csv('firefly_runs/data/spear_ttv.csv')
    assert table.faplong[0] == 4
    assert table.isna()[['red_chi2', 'fap', 'o-c_period']].all(axis=None)


def test_a_period_without_uncertainty_is_fixed(run_folder):
    archive.catalog.load()
    archive.catalog.nasa['pl_orbpererr1'] = np.nan
    pr = pd.DataFrame({'Parameter': ['P', 't0'], 'Distribution': ['gaussian'] * 2,
                       'Input_A': [4.0, 1.0], 'Input_B': [0.004, 0.007]})
    Retrieval('WASP-39 b', FitConfig(mission='jwst'))._constrain_period(pr)
    assert pr.Distribution[0] == 'fixed' and pr.Input_B[0] == ''
    assert pr.Input_B[1] == 0.007


def test_no_transits_stops_before_the_fit(run_folder, monkeypatch):
    from firefly.missions import TessMission
    monkeypatch.setattr(TessMission, 'download', lambda self: ([], []))
    run = Retrieval('WASP-39 b', FitConfig())
    run.t0, run.P, run.t14 = 1.0, 1.0, 1.0
    with pytest.raises(RuntimeError, match='No transits'):
        run.prepare_curves()


def test_the_plot_setting_is_not_overwritten_by_quick_plots(run_folder, monkeypatch):
    from firefly import retrieval
    seen = {}
    monkeypatch.setattr(retrieval, 'run_retrieval', lambda *a, **k: seen.update(k))
    monkeypatch.setattr(retrieval.output, 'quick_plot', lambda *a, **k: None)
    pd.DataFrame({'Time': [1.0], 'Flux': [1.0], 'Flux_err': [0.1]}).to_csv('c.csv')
    config = FitConfig(plot=True, level_bound=False)
    config.resolve()
    run = Retrieval('WASP-39 b', config)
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
    [archive_path] = Path('firefly_runs/Exception').glob('*.zip')
    with zipfile.ZipFile(archive_path) as z:
        assert 'the real problem' in z.read('WASP-39 b/traceback.txt').decode()


@pytest.mark.parametrize('name', ['oec', 'org'])
def test_a_missing_optional_archive_loads_empty(run_folder, monkeypatch, name):
    monkeypatch.setattr(archive.ArchiveCatalog, 'refresh', lambda self: None)
    Path(f'firefly_runs/data/{name}.csv.gz').unlink()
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
    mission = tess.TessMission('WASP-18 b', 'firefly_runs/WASP-18 b', tic_id='1')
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



def _tess_run_with_curves(config, tmp_curve_time):
    """A Retrieval with priors written and one curve at the given time."""
    run = Retrieval('WASP-18 b', config)
    Path(run.exo_folder).mkdir(parents=True, exist_ok=True)
    run.load_priors(run.archive)
    curve = Path(run.exo_folder) / 'c.csv'
    pd.DataFrame({'Time': [tmp_curve_time, tmp_curve_time + 0.01],
                  'Flux': [1, 1], 'Flux_err': [1, 1]}).to_csv(curve, index=False)
    curves = run.curve_set()
    curves.curves = [(str(curve), 0)]
    return run, curves


def _prior(run, name):
    return pd.read_csv(run.priors_csv).set_index('Parameter').loc[name]


def test_tess_priors_are_centred_on_the_data(run_folder):
    archive.catalog.load()
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), 0)
    t0, P = run.t0, run.P
    # a curve 3000 orbits after the archive t0
    curve_time = t0 + 3000 * P + 0.2 * P
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), curve_time)
    run.adapt_priors(curves)
    assert float(_prior(run, 't0').Input_A) == pytest.approx(t0 + 3000 * P)
    assert _prior(run, 'P').Distribution in ('gaussian', 'fixed')
    p_sigma = _prior(run, 'P').Input_B
    assert not (p_sigma == p_sigma and float(p_sigma) == pytest.approx(P * 1e-3))


def test_ttv_and_hand_edited_priors_are_left_alone(run_folder):
    archive.catalog.load()
    for config in (FitConfig(fit_ttv=True), FitConfig(archive='nasa', edit_priors=True)):
        run, curves = _tess_run_with_curves(config, 2460000)
        before = Path(run.priors_csv).read_text()
        run.adapt_priors(curves)
        assert Path(run.priors_csv).read_text() == before


def test_jwst_modes_are_listed_and_a_mixed_fit_is_warned_about(capsys):
    from firefly.missions.jwst import JwstMission
    mission = JwstMission('WASP-39 b', 'firefly_runs/WASP-39 b')
    mission.report_modes([('a', 2e-4), ('b', 1e-2)])
    out = capsys.readouterr().out
    assert 'a: 2.0e-04' in out and 'b: 1.0e-02' in out and 'Warning' in out
    # restricting to an instrument can still leave several modes (NIRSpec has four)
    JwstMission('WASP-39 b', 'x', ['NIRSpec']).report_modes([('a', 2e-4), ('b', 1e-2)])
    assert 'Warning' in capsys.readouterr().out
    mission.report_modes([('a', 2e-4)])
    assert 'Warning' not in capsys.readouterr().out


def _folded_points(left_n, right_n, limit=0.17):
    """A transit from phase -0.015 to 0.015 with different point densities each side."""
    from firefly.results import near_transit        # noqa: F401
    phase = np.concatenate([np.linspace(-limit, 0, left_n), np.linspace(0, limit, right_n)])
    model = np.where(np.abs(phase) < 0.015, 0.98, 1.)
    return pd.DataFrame({'Phase': phase, 'Best fit curve': model})


def test_the_density_window_is_centred_on_the_transit():
    from firefly.results import near_transit
    kept = near_transit(_folded_points(4000, 1000))      # four times denser on the left
    assert kept.Phase.min() == pytest.approx(-kept.Phase.max(), abs=2e-3)
    assert kept.Phase.max() == pytest.approx(0.015 + 2.5 * 0.03, abs=2e-3)


def test_the_density_window_keeps_everything_when_the_transit_is_at_the_edge():
    from firefly.results import near_transit
    df = _folded_points(2000, 2000)
    df = df[df.Phase > -0.02]                            # almost no baseline before it
    assert len(near_transit(df)) == len(df)


def test_a_narrow_period_prior_follows_the_archive_the_period_came_from(run_folder):
    """A period that differs from NASA's (as another archive's can) widens the P prior."""
    archive.catalog.load()
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), 0)
    nasa = archive.catalog.nasa
    nasa_P = float(nasa.loc[nasa.pl_name == 'WASP-18 b', 'pl_orbper'].iloc[0])
    run.P = nasa_P + 5e-4                       # the chosen archive disagrees by 5e-4 d
    pr = pd.read_csv(run.priors_csv)
    sigma = run._constrain_period(pr)
    assert sigma == pytest.approx(5e-4, rel=1e-3)


def test_the_t0_prior_is_widened_by_the_period_error_over_the_epochs_moved(run_folder):
    archive.catalog.load()
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), 0)
    t0, P = run.t0, run.P
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), t0 + 5000 * P)
    run.adapt_priors(curves)
    sigma_P = float(_prior(run, 'P').Input_B)
    assert float(_prior(run, 't0').Input_B) == pytest.approx(
        max(0.007, 5000 * sigma_P), rel=1e-6)


def test_priors_the_user_was_asked_to_edit_are_not_overwritten(run_folder, monkeypatch):
    archive.catalog.load()
    run, curves = _tess_run_with_curves(FitConfig(archive='nasa'), 2460000)
    monkeypatch.setattr('builtins.input', lambda prompt='': 'y')
    repack = run.load_priors('nasa')
    repack.loc[0, repack.columns[1]] = float('nan')      # a missing value
    run.check_priors(repack)
    before = Path(run.priors_csv).read_text()
    run.adapt_priors(curves)
    assert Path(run.priors_csv).read_text() == before


def test_a_seed_makes_the_curve_choice_repeat():
    import random

    def chosen(seed):
        curves = CurveSet(2455000, 1, 90, 0.25, 12, seed=seed)
        curves.curves = [(f'c{i}.csv', 0) for i in range(60)]
        random.random()             # other code drawing from `random` changes nothing
        curves.sample_each_filter(0.2)
        return curves.curves

    assert chosen(7) == chosen(7)
    assert chosen(7) != chosen(8)


def test_seeding_changes_no_process_wide_state(capsys):
    import random
    random.seed(1)
    expected = random.random()
    random.seed(1)
    FireflyRun('WASP-18 b', FitConfig(seed=5)).seed_sampling()
    assert 'seeded with 5' in capsys.readouterr().out
    assert random.random() == expected          # and no seed says nothing:
    FireflyRun('WASP-18 b', FitConfig()).seed_sampling()
    assert 'seeded' not in capsys.readouterr().out


def test_a_numpy_integer_seed_works():
    curves = CurveSet(2455000, 1, 90, 0.25, 12, seed=np.int64(3))
    curves.curves = [(f'c{i}.csv', 0) for i in range(10)]
    curves.sample_each_filter(0.5)
    assert len(curves) == 5


def test_asymmetric_errors_are_read_and_missing_ones_are_nan(tmp_path):
    from firefly.results import read_asymmetric_errors
    path = tmp_path / 'results_with_asymmetric_errors.csv'
    pd.DataFrame({'Parameter': ['P', 't0', 'a/r*', 'rp/r*', 'inc', 'q0'],
                  'Telescope': '-', 'Filter': ['-', '-', '-', 0, '-', 0], 'Epoch': '-',
                  'Best': [4.05, 2.46e6, 11.5, 0.14, 87.9, 0.36],
                  'Lower_error': [-1e-6, -5e-4, -0.30, -0.0011, -0.29, -0.017],
                  'Upper_error': [2e-6, 3e-4, 0.31, 0.0010, 0.35, 0.024]}
                 ).to_csv(path, index=False)
    got = read_asymmetric_errors(path)
    assert got['a_rs_lower'] == -0.30 and got['a_rs_upper'] == 0.31
    assert got['pl_orbincl_upper'] == 0.35 and len(got) == 10
    missing = read_asymmetric_errors(tmp_path / 'nothing.csv')
    assert len(missing) == 10 and all(np.isnan(v) for v in missing.values())
    path.write_text('Parameter,Best\nP,1\n')              # a file with other columns
    assert all(np.isnan(v) for v in read_asymmetric_errors(path).values())


def test_fit_results_carry_the_asymmetric_errors_of_the_same_folder(tmp_path):
    complete = tmp_path / 'Complete_results.csv'
    rows = [(p, '-', '-', '-', v, e) for p, v, e in [
        ('P', 4.05, 1e-6), ('t0', 2.46e6, 2e-4), ('a/AU', 0.05, 0.002),
        ('a/r*', 11.5, 0.3), ('inc', 87.9, 0.3)]]
    rows += [('rp/r*', '-', 0, '-', 0.14, 0.001), ('q0', '-', 0, '-', 0.36, 0.02),
             ('q1', '-', 0, '-', 0.31, 0.02), ('u0', '-', 0, '-', 0.3, 0.02),
             ('u1', '-', 0, '-', 0.2, 0.02), ('ecc', '-', '-', '-', 0, '-'),
             ('w', '-', '-', '-', 90, '-')]
    pd.DataFrame(rows, columns=['Parameter', 'Telescope', 'Filter', 'Epoch', 'Best',
                                'Error']).to_csv(complete, index=False)
    without = FitResults(str(complete)).parameters()
    assert np.isnan(FitResults(str(complete)).asymmetric['a_rs_lower'])
    assert without['pl_orbper'] == 4.05 and 'a_rs_lower' not in without
    pd.DataFrame({'Parameter': ['a/r*'], 'Best': [11.5], 'Lower_error': [-0.25],
                  'Upper_error': [0.35]}
                 ).to_csv(tmp_path / 'results_with_asymmetric_errors.csv', index=False)
    with_ = FitResults(str(complete)).asymmetric
    assert with_['a_rs_lower'] == -0.25 and with_['a_rs_upper'] == 0.35
    assert np.isnan(with_['pl_orbper_lower'])           # not in that file


def test_curves_are_counted_per_filter():
    curves = CurveSet(2455000, 4, 100, 0.25, 12)
    assert curves.curves_per_filter() == {}
    curves.curves = [('a', 0), ('b', 2), ('c', 2), ('d', 2)]
    assert curves.curves_per_filter() == {0: 1, 2: 3}
