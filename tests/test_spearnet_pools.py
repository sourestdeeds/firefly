"""ADR 0092: the pools and executors which SPEARNET's performance changes make are Firefly's quiet, watched ones."""
import concurrent.futures
import multiprocessing
import os
import signal
import types

import pytest

from firefly.console import workers


def _say(x):
    print('from a worker', x)
    return x, os.getpid()


def _die(x):
    os.kill(os.getpid(), signal.SIGKILL)


_GIVEN = []


def _keep(value):
    _GIVEN.append(value)


def _given(x):
    return list(_GIVEN)


def hooked(tmp_path):
    retriever = types.SimpleNamespace(mp=multiprocessing, ProcessPoolExecutor=concurrent.futures.ProcessPoolExecutor)
    watch = workers._Unwatched()
    return retriever, workers.hook(retriever, str(tmp_path), watch, workers.WorkerGuards())


def test_the_workers_of_an_executor_are_quiet(tmp_path, capfd):
    retriever, undo = hooked(tmp_path)
    with retriever.ProcessPoolExecutor(max_workers=2) as pool:
        got = list(pool.map(_say, [1, 2]))
        one = pool.submit(_say, 3).result()
    undo()
    assert [x for x, _ in got] == [1, 2] and one[0] == 3 and 'from a worker' not in capfd.readouterr().out
    assert any('from a worker' in p.read_text() for p in tmp_path.glob('worker_*.log'))
    assert retriever.mp is multiprocessing and retriever.ProcessPoolExecutor is concurrent.futures.ProcessPoolExecutor


def test_a_killed_worker_of_an_executor_is_reported(tmp_path):
    retriever, undo = hooked(tmp_path)
    with pytest.raises(workers.WorkerDied, match='killed by signal 9'):
        with retriever.ProcessPoolExecutor(max_workers=2) as pool:
            list(pool.map(_die, [1, 2]))
    undo()


def test_no_context_forks_and_a_given_initializer_still_runs(tmp_path):
    retriever, undo = hooked(tmp_path)
    context = retriever.mp.get_context('fork')
    assert context is retriever.mp                          # the platform's own start method, through the proxy
    pool = context.Pool(1, initializer=_keep, initargs=('the data',))
    try:
        assert pool.map(_given, [0]) == [['the data']]
    finally:
        pool.close()
        pool.join()
    undo()
