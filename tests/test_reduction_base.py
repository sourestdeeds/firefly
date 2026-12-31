"""
What reductions share (ADR 0032), with a toy reduction that is not Iraclis: the cache outside the run folder keyed by the
tool's version, the skip of what is reduced, and the refusal before any download. Nothing here reduces real data.
"""
from pathlib import Path

import pytest

from firefly.missions.hst_reduction import IraclisReduction
from firefly.missions.reduction import Reduction


class Toy(Reduction):
    kind, tool, version = 'toy', 'reducer', '2.0'
    calls = []
    found = [dict(name='a'), dict(name='b')]

    @classmethod
    def tool_version(cls):
        return cls.version

    def find(self):
        return 'Planet b', self.found if self.units is None else [u for u in self.found if u['name'] in self.units]

    def fetch(self, workdir, unit):
        self.calls.append(('fetch', unit['name']))

    def reduce(self, workdir, unit):
        self.calls.append(('reduce', unit['name']))
        (Path(workdir) / f"{unit['name']}.csv").write_text('x')


@pytest.fixture(autouse=True)
def fresh(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    Toy.calls = []
    Toy.version = '2.0'


def test_the_cache_is_under_firefly_data_keyed_by_kind_planet_and_tool_version(tmp_path):
    assert Toy.cache_folder('Planet b') == str(tmp_path.resolve() / 'firefly_runs' / 'data' / 'toy' / 'Planet_b' / 'reducer-2.0')
    Toy.version = '2.1'
    assert Toy.cache_folder('Planet b').endswith('reducer-2.1')          # a new version never reuses a reduction


def test_each_unit_is_fetched_then_reduced_and_a_second_run_does_nothing(capsys):
    name, folder, names, units = Toy('planet').run()
    assert (name, names) == ('Planet b', ['a', 'b']) and Path(folder).is_dir()
    assert Toy.calls == [('fetch', 'a'), ('reduce', 'a'), ('fetch', 'b'), ('reduce', 'b')]
    Toy.calls.clear()
    Toy('planet').run()
    assert Toy.calls == [] and capsys.readouterr().out.count('already reduced') == 2


def test_only_the_missing_unit_is_redone():
    Toy('planet').run()
    folder = Toy.cache_folder('Planet b')
    (Path(folder) / 'b.csv').unlink()
    Toy.calls.clear()
    Toy('planet').run()
    assert Toy.calls == [('fetch', 'b'), ('reduce', 'b')]


def test_a_new_tool_version_reduces_again():
    Toy('planet').run()
    Toy.calls.clear()
    Toy.version = '3.0'
    Toy('planet').run()
    assert len(Toy.calls) == 4


def test_units_can_be_named_and_nothing_found_is_an_error_before_any_download(tmp_path):
    assert Toy('planet', units=['b']).run()[2] == ['b']
    class Empty(Toy):
        def find(self):
            return 'Planet b', []
    with pytest.raises(ValueError, match='No toy data of Planet b'):
        Empty('planet').run()
    assert Toy.calls == [('fetch', 'b'), ('reduce', 'b')]               # the empty run fetched nothing


def test_iraclis_is_one_subclass_whose_units_are_visits():
    assert issubclass(IraclisReduction, Reduction)
    assert (IraclisReduction.kind, IraclisReduction.tool) == ('hst', 'iraclis')
    assert IraclisReduction('wasp43b').unit_name(dict(visit='iccz30')) == 'iccz30'
