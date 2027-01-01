"""
Step 1 of ADR 0029: the TESS-only and the multi-mission pipelines cut their curves with one shared method.
The dry run (validation/scoreboard/dry_run.py) showed the same priors, the same cut curves and the same fitting mode for all 14 scoreboard
planets (0 of 14 differ); these tests keep the two paths on that method.
"""
from types import SimpleNamespace

import pytest

from firefly.config import FitConfig
from firefly.missions import FilterSet, TessMission
from firefly.retrieval import Retrieval


class Recorder:
    """A CurveSet that records how each file was cut."""

    def __init__(self):
        self.calls = []
        self.curves = []

    def split(self, csv, filter_idx=0, normalised=False, label=None, **info):
        self.calls.append((csv, filter_idx, normalised, label, info))
        self.curves.append(csv)

    def __len__(self):
        return len(self.curves)


def test_every_file_is_cut_with_its_filter_label_and_facts():
    rec = Recorder()
    pairs = [(0, '/x/tess-s0050-a.csv'), (1, '/x/other.csv')]
    Retrieval.cut_curves(None, rec, pairs, normalised=True, info=lambda csv: {'detrending': csv[-5]})
    assert rec.calls == [('/x/tess-s0050-a.csv', 0, True, 'sector 50', {'detrending': 'a'}),
                         ('/x/other.csv', 1, True, None, {'detrending': 'r'})]


def test_a_generator_is_cut_as_it_arrives_and_nothing_is_said_without_a_title(capsys):
    rec = Recorder()
    seen = []

    def arrivals():
        for i in range(3):
            seen.append(len(rec.calls))            # the files already cut when this one arrives
            yield 0, f'/x/{i}.csv'

    Retrieval.cut_curves(None, rec, arrivals(), normalised=False)
    assert seen == [0, 1, 2] and [c[2] for c in rec.calls] == [False] * 3 and capsys.readouterr().out == ''


def test_the_tess_only_path_takes_its_curves_through_fetch_and_does_not_normalise_them(monkeypatch, tmp_path):
    rec = Recorder()
    fetched = []

    def fetch(self, filters):
        fetched.append(filters)
        yield 0, '/x/tess-s0001-a.csv'
        yield 0, '/x/tess-s0002-a.csv'

    monkeypatch.setattr(TessMission, 'fetch', fetch)
    monkeypatch.setattr(TessMission, 'download', lambda self: pytest.fail('the TESS-only path must use fetch, as every mission does'))
    monkeypatch.setattr(Retrieval, 'curve_set', lambda self: rec)
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'sample_each_filter', lambda self, fraction: None, raising=False)
    monkeypatch.setattr(Recorder, 'compact_filters', lambda self, rows, *rest: (rows, *rest), raising=False)
    retrieval = Retrieval('WASP-39 b', FitConfig())
    assert retrieval.prepare_curves()[0] is rec
    assert isinstance(fetched[0], FilterSet)
    assert [c[:4] for c in rec.calls] == [('/x/tess-s0001-a.csv', 0, False, 'sector 1'),
                                          ('/x/tess-s0002-a.csv', 0, False, 'sector 2')]


def test_the_multi_mission_path_normalises_and_passes_each_missions_facts(monkeypatch, tmp_path, capsys):
    rec = Recorder()

    class Mission:
        name = 'fake'
        exposure = None
        timed = True
        lost = ()

        def settings(self):
            return None

        def fetch(self, filters):
            self.lost = ['night 2']                      # found, and not delivered
            yield filters.add('F', 'f.csv', '', 'F', self), '/x/a.csv'

        def presplit(self, filters):
            return iter(())

        def curve_info(self, csv):
            return {'source_epoch': 7}

    monkeypatch.setattr(Retrieval, 'chosen_missions', lambda self: [Mission()])
    monkeypatch.setattr(Retrieval, 'curve_set', lambda self: rec)
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'by_filter', lambda self, labels: [('F', 1, 3)], raising=False)
    monkeypatch.setattr(Recorder, 'sample_each_filter', lambda self, f: None, raising=False)
    monkeypatch.setattr(Recorder, 'compact_filters', lambda self, rows, *rest: (rows, *rest), raising=False)
    retrieval = Retrieval('WASP-39 b', FitConfig(mission=['tess', 'jwst']))
    retrieval.prepare_curves()
    assert rec.calls == [('/x/a.csv', 0, True, None, {'source_epoch': 7})]
    assert retrieval.lost == {'FAKE': ['night 2']} and 'Warning: 1 FAKE observation could not be downloaded' in ' '.join(capsys.readouterr().out.split())


# --- step 2: one adapt_priors ---------------------------------------------------------------------------

def priors_file(tmp_path):
    import pandas as pd
    path = tmp_path / 'priors.csv'
    pd.DataFrame([['P', 'gaussian', 4.2345, 0.0042, None], ['t0', 'gaussian', 2455000.0, 0.007, None],
                  ['inc', 'gaussian', 88.6, 3.0, None], ['rp', 'uniform', 0.04, 0.12, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(path, index=False)
    return path


def adapt(retrieval_class, tmp_path, n_filters=None, monkeypatch=None, **config):
    import pandas as pd
    retrieval = retrieval_class('HAT-P-26 b', FitConfig(**config))
    retrieval.priors_csv = str(priors_file(tmp_path))
    seen = []
    monkeypatch.setattr(retrieval_class, 'centre_ephemeris', lambda self, pr, curves: seen.append(1) or pr)
    retrieval.adapt_priors(object(), *([] if n_filters is None else [n_filters]))
    return pd.read_csv(retrieval.priors_csv), seen


def test_the_tess_only_path_gets_one_rp_row_and_its_priors_are_centred(tmp_path, monkeypatch):
    table, seen = adapt(Retrieval, tmp_path, monkeypatch=monkeypatch)
    assert seen == [1] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp']
    assert table.iloc[-1].tolist()[:3] == ['rp', 'uniform', 0.04] and table.iloc[-1]['Filter'] == 0


def test_every_filter_of_the_multi_mission_path_gets_its_own_rp_row(tmp_path, monkeypatch):
    table, seen = adapt(Retrieval, tmp_path, n_filters=3, monkeypatch=monkeypatch, mission=['tess', 'jwst'])
    assert seen == [1] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp', 'rp', 'rp']
    assert table[table['Parameter'] == 'rp']['Filter'].tolist() == [0, 1, 2]


@pytest.mark.parametrize('config', [dict(fit_ttv=True), dict(edit_priors=True)])
def test_a_ttv_fit_or_an_unattended_off_run_keeps_the_users_priors(tmp_path, monkeypatch, config):
    table, seen = adapt(Retrieval, tmp_path, monkeypatch=monkeypatch, **config)
    assert seen == [] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp']


def test_priors_the_user_was_asked_to_edit_are_kept(tmp_path, monkeypatch):
    retrieval = Retrieval('HAT-P-26 b', FitConfig())
    assert not retrieval.priors_locked()
    retrieval.priors_edited = True
    assert retrieval.priors_locked()
    assert not Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst'])).priors_locked()


# ---------------------------------------------------------------------------------------------------------
# Step 3 of ADR 0029: one post_process shell, the pipelines fill its hooks
# ---------------------------------------------------------------------------------------------------------
def test_the_shell_runs_its_steps_in_order_and_returns_the_archive_below_firefly(tmp_path, monkeypatch):
    from firefly import retrieval
    monkeypatch.chdir(tmp_path)
    seen = []

    class Steps(Retrieval):
        def run(self):
            pass

        def write_variables(self):
            seen.append('variables')

        def make_plots(self, labels, owners, transits):
            seen.append(('plots', labels, transits))
            return 'made'

        def archive_name(self, now):
            seen.append('name')
            return 'folded', f'WASP-43 b {now}'

        def clear_quicksaves(self):
            seen.append('clear')

        def summarise(self, made, transits, now):
            seen.append(('summary', made, transits))

        def remove_run_folder(self):
            seen.append('remove')

    monkeypatch.setattr(retrieval.output, 'zip_target', lambda name, planet: seen.append(('zip', name)))
    monkeypatch.setattr(retrieval.output, 'timestamp', lambda: 'NOW')
    run = Steps('WASP-43 b', FitConfig())
    assert run.post_process(['TESS'], [None], 9) == 'folded/WASP-43 b NOW'
    assert seen == ['variables', ('plots', ['TESS'], 9), 'name', 'clear', ('summary', 'made', 9), ('zip', 'firefly_runs/folded/WASP-43 b NOW'), 'remove']
    assert (tmp_path / 'firefly_runs' / 'folded').is_dir()


def test_the_zip_is_named_and_placed_as_each_pipeline_always_did():
    tess = Retrieval('WASP-43 b', FitConfig(fitting_mode='folded'))
    assert tess.archive_name('NOW') == ('folded', 'WASP-43 b NASA SPOC NOW')
    ttv = Retrieval('WASP-43 b', FitConfig(fit_ttv=True, fitting_mode='individual'))
    assert ttv.archive_name('NOW') == ('ttv/individual', 'WASP-43 b SPEARNET SPOC NOW')
    cfg = FitConfig(mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
    cfg.resolve()
    assert Retrieval('WASP-39 b', cfg).archive_name('NOW') == ('', 'WASP-39 b TESS+JWST NOW')


def test_the_run_folder_goes_always_for_a_tess_only_run_and_only_when_clean_for_the_others(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for cls, cfg, goes in ((Retrieval, FitConfig(clean=False), True), (Retrieval, FitConfig(mission=['tess', 'jwst'], clean=False), False),
                           (Retrieval, FitConfig(mission=['tess', 'jwst'], clean=True), True)):
        cfg.resolve()
        run = cls('P b', cfg)
        (tmp_path / run.exo_folder).mkdir(parents=True, exist_ok=True)
        run.remove_run_folder()
        assert (not (tmp_path / run.exo_folder).exists()) is goes


# ---------------------------------------------------------------------------------------------------------
# Step 4 of ADR 0029: the defaults that depend on the missions are properties of the missions
# ---------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize('missions, limits, multiplier, jitter', [
    (['tess'], None, 10., False),                          # the limits follow the curves (ADR 0055), the multiplier 10 (ADR 0090), the noise term on request (ADR 0084)
    (['jwst'], [[-1, 1]], 10., True), (['hst'], [[-1, 1]], 10., True),
    (['tess', 'jwst'], None, 10., True), (['tess', 'hst'], None, 10., True),                     # and with TESS among others (ADR 0062)
    (['kepler'], [[-1, 1]], 1., True), (['k2'], [[-1, 1]], 1., True), (['cheops'], [[-1, 1]], 1., True),
    (['tess', 'kepler'], None, 1., True), (['tess', 'cheops', 'jwst'], None, 10., True), (['kepler', 'jwst'], [[-1, 1]], 10., True),
])
def test_the_defaults_follow_the_missions_as_they_did_when_they_were_read_off_the_names(missions, limits, multiplier, jitter):
    config = FitConfig(mission=missions)
    config.resolve()
    assert config.detrending_limits == limits
    assert config.ldtk_uncertainty_multiplier == multiplier and config.error_scaling == jitter
    assert config.as_before is (missions == ['tess'])


def test_a_given_setting_is_kept():
    config = FitConfig(mission=['jwst'], detrending_limits=[[-5, 5]], ldtk_uncertainty_multiplier=3., error_scaling=False)
    config.resolve()
    assert config.detrending_limits == [[-5, 5]] and config.ldtk_uncertainty_multiplier == 3. and config.error_scaling is False


@pytest.mark.parametrize('given, used', [(None, 10.), (1., 1.), (3., 3.)])
def test_the_limb_darkening_multiplier_of_a_lone_tess_run_is_ten_unless_one_is_given(given, used, capsys):
    """ADR 0090: 10 since 0.80.0, where the fourteen planets came closer to the published values; before, TransitFit's own 1 held."""
    config = FitConfig(ldtk_uncertainty_multiplier=given)
    config.resolve()
    options = Retrieval('X b', config).transitfit_options()
    assert options['ldtk_uncertainty_multiplier'] == used
    assert set(options) - {'ldtk_uncertainty_multiplier'} == {'allow_ttv', 'normalise_limits'} and capsys.readouterr().out == ''


@pytest.mark.parametrize('given, there', [(None, False), (False, False), (True, True)])
def test_the_noise_term_of_a_lone_tess_run_is_used_only_if_it_is_asked_for(given, there, capsys):
    """ADR 0084: until 0.72.0 it was ignored with a message. Without it the call to TransitFit is as before: the argument is not in it."""
    config = FitConfig(error_scaling=given)
    config.resolve()
    options = Retrieval('X b', config).transitfit_options()
    assert ('error_scaling' in options) == there and options.get('error_scaling_limits') == ([1e-7, 1e-2] if there else None)
    assert set(options) - {'error_scaling', 'error_scaling_limits'} == {'allow_ttv', 'normalise_limits', 'ldtk_uncertainty_multiplier'} and capsys.readouterr().out == ''


def test_the_two_attributes_live_on_the_missions():
    from firefly.missions import MISSIONS
    assert [n for n, m in MISSIONS.items() if m.alone_as_before] == ['tess']
    assert {n: m.ldtk_multiplier for n, m in MISSIONS.items() if m.ldtk_multiplier != 1.0} == {'jwst': 10.0, 'hst': 10.0}


# ---------------------------------------------------------------------------------------------------------
# Step 5 of ADR 0029: TessRetrieval is gone, TESS alone is the one-mission case of Retrieval
# ---------------------------------------------------------------------------------------------------------
def test_there_is_no_tess_retrieval_and_every_mission_choice_gets_the_one_class():
    import firefly.retrieval as module
    from firefly.runner import FireflyRun
    assert not hasattr(module, 'TessRetrieval')
    for missions in (['tess'], ['jwst'], ['tess', 'jwst']):
        config = FitConfig(mission=missions)
        assert type(FireflyRun('WASP-43 b', config).pipeline()) is Retrieval


def steps(monkeypatch, tmp_path, **settings):
    """The methods run() calls, in order, for the settings given, with every one of them replaced by a recorder."""
    import pandas as pd
    monkeypatch.chdir(tmp_path)
    seen = []

    def note(name, result=None):
        def method(self, *args, **kwargs):
            seen.append(name)
            return result
        monkeypatch.setattr(Retrieval, name, method)

    for name in ('check_priors', 'check_placement', 'choose_fitting_mode', 'write_fitting_mode', 'adapt_priors', 'quick_plots',
                 'check_fold', 'check_inclination', 'check_curve_levels', 'show_results', 'fit'):
        note(name)
    note('load_priors', pd.DataFrame({'Parameter': ['P']}))
    note('smearing_factors', {})
    note('post_process', 'archive')
    curves = type('Curves', (), {'write_data_paths': lambda self, path: None, '__len__': lambda self: 1, 'curves': [('a.csv', 0)]})()
    monkeypatch.setattr(Retrieval, 'prepare_curves', lambda self: (curves, [[0, 'f.csv', '']], ['TESS'], [None]))
    monkeypatch.setattr('firefly.retrieval._clean_ldtk_cache', lambda path: seen.append('clean ldtk'))
    config = FitConfig(**settings)
    config.resolve()
    run = Retrieval('WASP-43 b', config)
    assert run.run() == 'archive'
    return seen


def test_every_run_checks_the_priors_and_only_tess_alone_plots_the_split_curves(monkeypatch, tmp_path):
    tess = steps(monkeypatch, tmp_path)
    assert tess == ['load_priors', 'check_priors', 'check_placement', 'choose_fitting_mode', 'write_fitting_mode', 'adapt_priors',
                    'smearing_factors', 'quick_plots', 'clean ldtk', 'fit', 'check_fold', 'check_inclination', 'check_curve_levels',
                    'show_results', 'post_process']
    other = steps(monkeypatch, tmp_path, mission=['tess', 'jwst'])
    assert other == [s for s in tess if s != 'quick_plots']


def test_a_ttv_fit_is_refused_for_every_mission_choice_but_tess_alone(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    config = FitConfig(mission=['tess', 'jwst'], fit_ttv=True)
    config.resolve()
    monkeypatch.setattr(Retrieval, 'load_priors', lambda self, *a, **k: pytest.fail('the run must be refused before it loads anything'))
    with pytest.raises(ValueError, match='fit_ttv is not supported'):
        Retrieval('WASP-43 b', config).run()
    assert steps(monkeypatch, tmp_path, fit_ttv=True)[-1] == 'post_process'      # TESS alone gets as far as the end


def test_editing_locks_the_priors_of_every_run_and_ttv_those_of_tess_alone(tmp_path, monkeypatch):
    for setting in (dict(edit_priors=True), dict(fit_ttv=True), dict(edit_priors=True, mission=['tess', 'jwst'])):
        assert Retrieval('HAT-P-26 b', FitConfig(**setting)).priors_locked()
    assert not Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst'])).priors_locked()
    table, seen = adapt(Retrieval, tmp_path, n_filters=2, monkeypatch=monkeypatch, mission=['tess', 'jwst'], edit_priors=True)
    assert seen == [] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp', 'rp']                # not centred, and each filter has its row
    assert table[table.Parameter == 'rp'][['Input_A', 'Filter']].values.tolist() == [[0.04, 0], [0.04, 1]]


def test_the_radius_the_user_wrote_for_a_filter_is_kept(tmp_path, monkeypatch):
    import pandas as pd
    retrieval = Retrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst'], edit_priors=True))
    retrieval.priors_csv = str(priors_file(tmp_path))
    pr = pd.read_csv(retrieval.priors_csv)
    pd.concat([pr, pd.DataFrame([['rp', 'uniform', 0.06, 0.08, 1]], columns=pr.columns)]).to_csv(retrieval.priors_csv, index=False)
    retrieval.adapt_priors(object(), 3)
    rp = pd.read_csv(retrieval.priors_csv).query("Parameter == 'rp'")
    assert rp[['Input_A', 'Input_B', 'Filter']].values.tolist() == [[0.04, 0.12, 0], [0.06, 0.08, 1], [0.04, 0.12, 2]]


def test_a_joint_run_with_no_terminal_to_ask_stops_before_it_downloads(tmp_path, monkeypatch):
    import pandas as pd
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(Retrieval, 'load_priors', lambda self, *a, **k: pd.DataFrame({'Parameter': ['P'], 'Input A': [4.]}))
    monkeypatch.setattr(Retrieval, 'prepare_curves', lambda self: pytest.fail('it must ask first'))
    monkeypatch.setattr('builtins.input', lambda prompt: (_ for _ in ()).throw(EOFError))
    config = FitConfig(mission=['tess', 'jwst'], edit_priors=True)
    config.resolve()
    with pytest.raises(SystemExit, match='no terminal to ask'):
        Retrieval('HAT-P-26 b', config).run()


def test_the_old_name_is_refused():
    with pytest.raises(TypeError, match='auto'):
        FitConfig(auto=False)


def test_tess_alone_gives_transitfit_its_own_defaults_for_the_options_that_do_not_apply_to_it():
    import inspect
    from firefly.transitfit import run_retrieval
    defaults = {k: v.default for k, v in inspect.signature(run_retrieval).parameters.items()}
    for settings in (dict(level_bound=False), dict(fit_ttv=True)):
        config = FitConfig(**settings)
        config.resolve()
        given = Retrieval('WASP-43 b', config).transitfit_options()
        assert set(given) == {'allow_ttv', 'ldtk_uncertainty_multiplier'} and given['allow_ttv'] is ('fit_ttv' in settings)
        assert given['ldtk_uncertainty_multiplier'] == 10.                          # ADR 0090
        for name in ('error_scaling', 'error_scaling_limits'):
            assert name not in given and defaults[name] in (1.0, False, None)
    config = FitConfig(mission=['tess', 'jwst'])
    config.resolve()
    assert Retrieval('WASP-39 b', config).transitfit_options() == dict(
        allow_ttv=False, ldtk_uncertainty_multiplier=10., error_scaling=True, error_scaling_limits=[1e-7, 1e-2], normalise_limits=[0.95, 1.05])


def test_a_single_filter_is_sampled_as_it_was_when_the_curves_were_pooled():
    """TESS alone used to draw from all the curves at once; the one pipeline uses sample_each_filter. For one filter the draw must be the same."""
    from math import ceil
    from natsort import natsorted
    from firefly.curves import CurveSet
    for fraction in (0.1, 0.3, 0.5, 0.99, 1.0):
        pooled, each = (CurveSet(1.0, 1.0, 0.1, 1, 1, seed=7) for _ in range(2))
        pooled.curves = each.curves = [(f'/x/c{i:03d}.csv', 0) for i in range(37)]
        pooled.curves = natsorted(pooled.rng.sample(pooled.curves, k=ceil(fraction * 37)), key=lambda c: c[0])
        each.sample_each_filter(fraction)
        assert pooled.curves == each.curves and len(pooled.curves) >= 1


def test_tess_alone_downloads_before_it_builds_the_curve_set_so_the_console_keeps_its_order(monkeypatch):
    """The window note comes from curve_set(); the earlier TESS-only pipeline fetched first, so the MAST line came before it."""
    order = []
    rec = Recorder()

    def fetch(self, filters):
        order.append('fetch')
        yield 0, '/x/tess-s0001-a.csv'

    monkeypatch.setattr(TessMission, 'fetch', fetch)
    monkeypatch.setattr(Retrieval, 'curve_set', lambda self: order.append('curve_set') or rec)
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'sample_each_filter', lambda self, fraction: None, raising=False)
    monkeypatch.setattr(Recorder, 'compact_filters', lambda self, rows, *rest: (rows, *rest), raising=False)
    Retrieval('WASP-39 b', FitConfig()).prepare_curves()
    assert order == ['fetch', 'curve_set']


def test_the_plots_hook_gives_tess_alone_its_own_plots_and_the_others_a_density_plot_per_filter(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    seen = []
    monkeypatch.setattr(Retrieval, 'make_plots_as_before', lambda self, transits: seen.append(('as before', transits)) or 'made')
    monkeypatch.setattr(Retrieval, 'density_plots', lambda self, owners: seen.append(('density', len(owners))))
    monkeypatch.setattr(Retrieval, 'collect_folded_plots', lambda self, n: seen.append(('folded', n)))
    tess = Retrieval('WASP-43 b', FitConfig())
    assert tess.make_plots(['TESS'], [None], 9) == 'made' and seen == [('as before', 9)]
    seen.clear()
    other = Retrieval('WASP-39 b', FitConfig(mission=['tess', 'jwst']))
    (tmp_path / other.exo_folder).mkdir(parents=True)
    assert other.make_plots(['TESS', 'JWST'], [None, None], 9) is None and seen == [('density', 2), ('folded', 2)]
    assert (tmp_path / other.exo_folder / 'filter_labels.csv').exists()


def test_tess_alone_cuts_with_a_progress_line(monkeypatch):
    titles = []

    def fetch(self, filters):
        yield 0, '/x/tess-s0001-a.csv'

    monkeypatch.setattr(TessMission, 'fetch', fetch)
    full = Recorder()
    full.curves = ['/x/a.csv']                            # something was cut, so the run goes on
    monkeypatch.setattr(Retrieval, 'curve_set', lambda self: full)
    monkeypatch.setattr(Retrieval, 'cut_curves', lambda self, curves, pairs, normalised, info=None, title=None: titles.append((normalised, title)))
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'by_filter', lambda self, labels: [('TESS', 1, 3)], raising=False)
    monkeypatch.setattr(Recorder, 'sample_each_filter', lambda self, f: None, raising=False)
    monkeypatch.setattr(Recorder, 'compact_filters', lambda self, rows, *rest: (rows, *rest), raising=False)
    Retrieval('WASP-39 b', FitConfig()).prepare_curves()
    assert titles == [(False, 'Cutting the light curves into epochs')]


def test_transitfit_gets_each_number_of_the_star_under_its_own_name(tmp_path, monkeypatch):
    """Four pairs that look alike: one given for another would only change the limb darkening, and no output would show it."""
    from firefly import retrieval
    monkeypatch.chdir(tmp_path)
    seen = {}
    monkeypatch.setattr(retrieval, 'run_retrieval', lambda *files, **given: seen.update(given, files=files))
    config = FitConfig()
    config.resolve()
    r = Retrieval('X b', config)
    config.detrending_limits = [[-1, 1]]
    r.host_T, r.host_logg, r.host_z, r.host_r = (5500, 50), (4.4, .1), (.02, .03), (.9, .04)
    r.run_transitfit('filters.csv')
    assert {k: seen[k] for k in ('host_T', 'host_logg', 'host_z', 'host_r')} == dict(host_T=(5500, 50), host_logg=(4.4, .1), host_z=(.02, .03), host_r=(.9, .04))
    assert seen['files'] == (r.data_paths, r.priors_csv, 'filters.csv')
