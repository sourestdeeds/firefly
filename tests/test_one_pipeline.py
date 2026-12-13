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
