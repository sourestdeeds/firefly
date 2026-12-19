"""
Step 1 of ADR 0029: the TESS-only and the multi-mission pipelines cut their curves with one shared method.
The dry run (validation/scoreboard/dry_run.py) showed the same priors, the same cut curves and the same fitting mode for all 14 scoreboard
planets (0 of 14 differ); these tests keep the two paths on that method.
"""
from types import SimpleNamespace

import pytest

from firefly.config import FitConfig
from firefly.missions import FilterSet, TessMission
from firefly.retrieval import MultiRetrieval, Retrieval, TessRetrieval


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
    monkeypatch.setattr(TessRetrieval, 'curve_set', lambda self: rec)
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'sample', lambda self, fraction: None, raising=False)
    retrieval = TessRetrieval('WASP-39 b', FitConfig())
    assert retrieval.prepare_curves() is rec
    assert isinstance(fetched[0], FilterSet)
    assert [c[:4] for c in rec.calls] == [('/x/tess-s0001-a.csv', 0, False, 'sector 1'),
                                          ('/x/tess-s0002-a.csv', 0, False, 'sector 2')]


def test_the_multi_mission_path_normalises_and_passes_each_missions_facts(monkeypatch, tmp_path):
    rec = Recorder()

    class Mission:
        name = 'fake'
        exposure = None
        timed = True

        def settings(self):
            return None

        def fetch(self, filters):
            yield filters.add('F', 'f.csv', '', 'F', self), '/x/a.csv'

        def presplit(self, filters):
            return iter(())

        def curve_info(self, csv):
            return {'source_epoch': 7}

    monkeypatch.setattr(MultiRetrieval, 'chosen_missions', lambda self: [Mission()])
    monkeypatch.setattr(MultiRetrieval, 'curve_set', lambda self: rec)
    monkeypatch.setattr(Recorder, 'cut_summary', lambda self: '', raising=False)
    monkeypatch.setattr(Recorder, 'by_filter', lambda self, labels: [('F', 1, 3)], raising=False)
    monkeypatch.setattr(Recorder, 'sample_each_filter', lambda self, f: None, raising=False)
    monkeypatch.setattr(Recorder, 'compact_filters', lambda self, rows, *rest: (rows, *rest), raising=False)
    retrieval = MultiRetrieval('WASP-39 b', FitConfig(mission=['tess', 'jwst']))
    retrieval.prepare_curves()
    assert rec.calls == [('/x/a.csv', 0, True, None, {'source_epoch': 7})]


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
    table, seen = adapt(TessRetrieval, tmp_path, monkeypatch=monkeypatch)
    assert seen == [1] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp']
    assert table.iloc[-1].tolist()[:3] == ['rp', 'uniform', 0.04] and table.iloc[-1]['Filter'] == 0


def test_every_filter_of_the_multi_mission_path_gets_its_own_rp_row(tmp_path, monkeypatch):
    table, seen = adapt(MultiRetrieval, tmp_path, n_filters=3, monkeypatch=monkeypatch, mission=['tess', 'jwst'])
    assert seen == [1] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp', 'rp', 'rp']
    assert table[table['Parameter'] == 'rp']['Filter'].tolist() == [0, 1, 2]


@pytest.mark.parametrize('config', [dict(fit_ttv=True), dict(auto=False)])
def test_a_ttv_fit_or_an_unattended_off_run_keeps_the_users_priors(tmp_path, monkeypatch, config):
    table, seen = adapt(TessRetrieval, tmp_path, monkeypatch=monkeypatch, **config)
    assert seen == [] and table['Parameter'].tolist() == ['P', 't0', 'inc', 'rp']


def test_priors_the_user_was_asked_to_edit_are_kept(tmp_path, monkeypatch):
    retrieval = TessRetrieval('HAT-P-26 b', FitConfig())
    assert not retrieval.priors_locked()
    retrieval.priors_edited = True
    assert retrieval.priors_locked()
    assert not MultiRetrieval('HAT-P-26 b', FitConfig(mission=['tess', 'jwst'])).priors_locked()


# ---------------------------------------------------------------------------------------------------------
# Step 3 of ADR 0029: one post_process shell, the pipelines fill its hooks
# ---------------------------------------------------------------------------------------------------------
def test_both_pipelines_end_through_the_one_shell():
    assert TessRetrieval.post_process is Retrieval.post_process and MultiRetrieval.post_process is Retrieval.post_process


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

    monkeypatch.setattr(retrieval, 'zip_target', lambda name, planet: seen.append(('zip', name)))
    monkeypatch.setattr(retrieval, 'timestamp', lambda: 'NOW')
    run = Steps('WASP-43 b', FitConfig())
    assert run.post_process(['TESS'], [None], 9) == 'folded/WASP-43 b NOW'
    assert seen == ['variables', ('plots', ['TESS'], 9), 'name', 'clear', ('summary', 'made', 9), ('zip', 'firefly/folded/WASP-43 b NOW'), 'remove']
    assert (tmp_path / 'firefly' / 'folded').is_dir()


def test_the_zip_is_named_and_placed_as_each_pipeline_always_did():
    tess = TessRetrieval('WASP-43 b', FitConfig(fitting_mode='folded'))
    assert tess.archive_name('NOW') == ('folded', 'WASP-43 b NASA SPOC NOW')
    ttv = TessRetrieval('WASP-43 b', FitConfig(fit_ttv=True, fitting_mode='individual'))
    assert ttv.archive_name('NOW') == ('ttv/individual', 'WASP-43 b SPEARNET SPOC NOW')
    cfg = FitConfig(mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
    cfg.resolve()
    assert MultiRetrieval('WASP-39 b', cfg).archive_name('NOW') == ('', 'WASP-39 b TESS+JWST NOW')


def test_the_run_folder_goes_always_for_a_tess_only_run_and_only_when_clean_for_the_others(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for cls, cfg, goes in ((TessRetrieval, FitConfig(clean=False), True), (MultiRetrieval, FitConfig(mission=['tess', 'jwst'], clean=False), False),
                           (MultiRetrieval, FitConfig(mission=['tess', 'jwst'], clean=True), True)):
        cfg.resolve()
        run = cls('P b', cfg)
        (tmp_path / run.exo_folder).mkdir(parents=True, exist_ok=True)
        run.remove_run_folder()
        assert (not (tmp_path / run.exo_folder).exists()) is goes


# ---------------------------------------------------------------------------------------------------------
# Step 4 of ADR 0029: the defaults that depend on the missions are properties of the missions
# ---------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize('missions, limits, multiplier, jitter', [
    (['tess'], [[-1000, 1000]], None, None),                          # the earlier pipeline's settings, the two options ignored
    (['jwst'], [[-1, 1]], 10., True), (['hst'], [[-1, 1]], 10., True),
    (['tess', 'jwst'], [[-1, 1]], 10., True), (['tess', 'hst'], [[-1, 1]], 10., True),
    (['kepler'], [[-1, 1]], 1., True), (['k2'], [[-1, 1]], 1., True), (['cheops'], [[-1, 1]], 1., True),
    (['tess', 'kepler'], [[-1, 1]], 1., True), (['tess', 'cheops', 'jwst'], [[-1, 1]], 10., True),
])
def test_the_defaults_follow_the_missions_as_they_did_when_they_were_read_off_the_names(missions, limits, multiplier, jitter):
    config = FitConfig(mission=missions)
    config.resolve()
    assert config.detrending_limits == limits
    assert config.ldtk_uncertainty_multiplier == multiplier and config.error_scaling == jitter
    assert config.as_before is (missions == ['tess'])


def test_a_given_setting_is_kept_and_a_lone_tess_run_says_it_ignores_the_two_options(capsys):
    config = FitConfig(mission=['jwst'], detrending_limits=[[-5, 5]], ldtk_uncertainty_multiplier=3., error_scaling=False)
    config.resolve()
    assert config.detrending_limits == [[-5, 5]] and config.ldtk_uncertainty_multiplier == 3. and config.error_scaling is False
    FitConfig(ldtk_uncertainty_multiplier=3.).resolve()
    assert 'only apply to fits that include a mission other than TESS' in ' '.join(capsys.readouterr().out.split())


def test_the_two_attributes_live_on_the_missions():
    from firefly.missions import MISSIONS
    assert [n for n, m in MISSIONS.items() if m.alone_as_before] == ['tess']
    assert {n: m.ldtk_multiplier for n, m in MISSIONS.items() if m.ldtk_multiplier != 1.0} == {'jwst': 10.0, 'hst': 10.0}
