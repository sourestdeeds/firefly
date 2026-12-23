"""The defaults are the settings that are tested (ADR 0068)."""
import inspect
import multiprocessing
import os

import pytest

from firefly import firefly
from firefly.config import FitConfig
from firefly.utils import processes


def resolved(**kwargs):
    config = FitConfig(**kwargs)
    config.resolve()
    return config


def test_the_defaults_are_those_of_the_runs():
    assert inspect.signature(firefly).parameters['nlive'].default == 800 == FitConfig().nlive
    assert inspect.signature(firefly).parameters['nprocs'].default is None


@pytest.mark.parametrize('cores, given', [(1, 1), (2, 1), (3, 1), (4, 2), (10, 8), (64, 8)])
def test_two_cores_are_left_and_no_more_than_eight_used(monkeypatch, cores, given):
    monkeypatch.setattr(processes, 'usable_cores', lambda: cores)
    assert processes.default_processes() == given == resolved().nprocs


def test_a_limit_on_the_cores_is_respected_where_the_system_tells_it(monkeypatch):
    monkeypatch.setattr(os, 'cpu_count', lambda: 64)
    monkeypatch.setattr(os, 'sched_getaffinity', lambda pid: {0, 1, 2, 3}, raising=False)
    assert processes.usable_cores() == 4
    monkeypatch.delattr(os, 'sched_getaffinity', raising=False)
    assert processes.usable_cores() == 64
    monkeypatch.setattr(os, 'cpu_count', lambda: None)
    assert processes.usable_cores() == 1


def test_a_number_that_is_given_is_used():
    assert resolved(nprocs=3).nprocs == 3 and resolved(nprocs=1).nprocs == 1 and resolved(nprocs=20).nprocs == 20


def test_a_model_of_the_users_script_gets_one_process(monkeypatch):
    monkeypatch.setattr(processes, 'usable_cores', lambda: 10)

    def mine(times, a):
        return times * a
    assert resolved(detrending_list=[['custom', mine]]).nprocs == 8                     # from a module: a worker can import it
    mine.__module__ = '__main__'
    assert resolved(detrending_list=[['custom', mine]]).nprocs == 1
    assert resolved(detrending_list=[['custom', mine]], nprocs=4).nprocs == 4


def in_a_worker(_):
    return processes.default_processes()


def test_a_worker_process_of_the_users_gets_one():
    """A real one: multiprocessing's pool workers may not start processes of their own."""
    with multiprocessing.get_context('spawn').Pool(1) as pool:
        assert pool.map(in_a_worker, [0]) == [1]


def test_the_record_holds_the_number_that_was_used(monkeypatch):
    monkeypatch.setattr(processes, 'usable_cores', lambda: 6)
    assert dict(resolved().record())['nprocs'] == 4 and dict(resolved().record())['nlive'] == 800
