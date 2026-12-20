"""ADR 0044: Firefly sets up its worker processes itself: the user's script is not imported by a worker (no `__main__` guard needed) and the BLAS
thread variables are set for the workers; both are undone when the pool ends."""
import multiprocessing
import os

import pytest

from firefly.console.workers import BLAS_VARIABLES, PoolProxy, WorkerGuards, defined_in_main

METHODS = ['spawn', 'fork']


class StubWatch:
    def begin(self):
        return False

    def end(self):
        pass


def proxy(method, tmp_path, keep_main=False):
    guards = WorkerGuards(keep_main)
    return PoolProxy(multiprocessing.get_context(method), str(tmp_path / 'worker_logs'), StubWatch(), guards), guards


@pytest.fixture
def clean_environment(monkeypatch):
    for name in BLAS_VARIABLES:
        monkeypatch.delenv(name, raising=False)


@pytest.mark.parametrize('method', METHODS)
def test_a_worker_has_the_blas_variables_at_one_unless_the_user_set_them(method, tmp_path, monkeypatch, clean_environment):
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip(f'no {method} on this platform')
    monkeypatch.setenv('OMP_NUM_THREADS', '3')
    pool_proxy, _ = proxy(method, tmp_path)
    pool = pool_proxy.Pool(2)
    try:
        seen = pool.map(os.getenv, list(BLAS_VARIABLES))
    finally:
        pool.terminate()
    assert dict(zip(BLAS_VARIABLES, seen)) == {'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OMP_NUM_THREADS': '3', 'VECLIB_MAXIMUM_THREADS': '1'}


@pytest.mark.parametrize('how', ['close', 'terminate'])
def test_the_environment_and_the_spawn_hook_are_restored_when_the_pool_ends(how, tmp_path, clean_environment):
    from multiprocessing import spawn
    hook = spawn.get_preparation_data
    pool_proxy, guards = proxy('spawn', tmp_path)
    pool = pool_proxy.Pool(1)
    assert all(os.environ.get(n) == '1' for n in BLAS_VARIABLES) and spawn.get_preparation_data is not hook
    getattr(pool, how)()
    if how == 'close':
        pool.join()
    assert not any(n in os.environ for n in BLAS_VARIABLES)
    assert spawn.get_preparation_data is hook and guards.depth == 0
    pool.terminate()                                         # a second end of the same pool changes nothing
    assert spawn.get_preparation_data is hook and guards.depth == 0


def test_a_pool_that_cannot_be_made_leaves_nothing_changed(clean_environment):
    from multiprocessing import spawn
    hook = spawn.get_preparation_data

    class Failing:
        def Pool(self, *a, **k):
            raise OSError('no processes')
    guards = WorkerGuards()
    with pytest.raises(OSError):
        PoolProxy(Failing(), 'worker_logs', StubWatch(), guards).Pool(2)
    assert spawn.get_preparation_data is hook and not any(n in os.environ for n in BLAS_VARIABLES)


def test_while_a_pool_exists_a_new_process_is_not_told_to_import_the_main_script(clean_environment):
    from multiprocessing import spawn
    guards = WorkerGuards()
    guards.enter()
    try:
        data = spawn.get_preparation_data('worker')
        assert 'init_main_from_name' not in data and 'init_main_from_path' not in data
        assert 'sys_path' in data                              # the rest of the preparation is kept: the worker can import Firefly and TransitFit
    finally:
        guards.exit()


def test_the_main_script_is_still_imported_for_a_model_defined_in_it(clean_environment):
    from multiprocessing import spawn
    hook = spawn.get_preparation_data
    guards = WorkerGuards(keep_main=True)
    guards.enter()
    try:
        assert spawn.get_preparation_data is hook
    finally:
        guards.exit()


def test_defined_in_main_finds_a_model_of_the_main_module_and_nothing_else():
    class Mine:
        pass
    Mine.__module__ = '__main__'

    def custom():
        pass
    custom.__module__ = '__main__'
    assert defined_in_main([['nth order', 2], ['custom', custom, 1]])
    assert defined_in_main([Mine()])
    assert not defined_in_main([['nth order', 2], ['off']])
    assert not defined_in_main([['custom', len]])
    assert not defined_in_main(None)


def test_nested_pools_keep_the_guards_until_the_last_ends(tmp_path, clean_environment):
    from multiprocessing import spawn
    hook = spawn.get_preparation_data
    pool_proxy, guards = proxy('spawn', tmp_path)
    first, second = pool_proxy.Pool(1), pool_proxy.Pool(1)
    first.terminate()
    assert guards.depth == 1 and os.environ.get('OMP_NUM_THREADS') == '1'
    second.terminate()
    assert guards.depth == 0 and spawn.get_preparation_data is hook and 'OMP_NUM_THREADS' not in os.environ
