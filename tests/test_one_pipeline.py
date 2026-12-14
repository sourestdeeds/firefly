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
