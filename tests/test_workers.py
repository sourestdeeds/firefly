"""Quiet worker processes and the batch count (ADR 0038): output to files, spawn and fork, the watch, the pool proxy."""
import io
import multiprocessing
import multiprocessing.pool
import os
import sys
import time

import pytest

import firefly.console as look
from firefly.console import workers
from firefly.console.workers import PoolProxy, WorkerWatch, quiet_pools, quiet_worker


@pytest.mark.parametrize('method', ['spawn', 'fork'])
def test_a_worker_writes_to_its_own_log_and_nothing_reaches_the_terminal(method, tmp_path, capfd):
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip(f'no {method} on this platform')
    folder = str(tmp_path / 'worker_logs')
    print('before the pool')                                     # the parent's own output is untouched
    pool = multiprocessing.get_context(method).Pool(2, initializer=quiet_worker, initargs=(folder,))
    try:
        pool.apply(print, ('a print in the worker',))
        pool.apply(os.write, (1, b'a C-level write to fd 1\n'))
        pool.apply(os.write, (2, b'a write to fd 2\n'))
        # the parent can read a line the moment it is written (the log is line buffered), with the pool still open
        seen = ''
        for _ in range(100):
            seen = ''.join(open(os.path.join(folder, n)).read() for n in os.listdir(folder))
            if 'a print in the worker' in seen:
                break
            time.sleep(0.05)
        assert 'a print in the worker' in seen
    finally:
        pool.close()
        pool.join()
    shown = capfd.readouterr()
    assert 'before the pool' in shown.out
    assert 'in the worker' not in shown.out + shown.err and 'fd 1' not in shown.out and 'fd 2' not in shown.err
    logs = sorted(os.listdir(folder))
    assert logs and all(n.startswith('worker_') and n.endswith('.log') for n in logs)
    text = ''.join(open(os.path.join(folder, n)).read() for n in logs)
    assert 'a print in the worker' in text and 'a C-level write to fd 1' in text and 'a write to fd 2' in text


def test_a_worker_that_cannot_write_its_log_discards_its_output_and_goes_on(tmp_path, capfd):
    blocked = tmp_path / 'not_a_folder'
    blocked.write_text('a file where the folder should be')
    pool = multiprocessing.get_context('spawn').Pool(1, initializer=quiet_worker, initargs=(str(blocked / 'worker_logs'),))
    try:
        assert pool.apply(abs, (-3,)) == 3                      # the worker works
        pool.apply(print, ('discarded',))
    finally:
        pool.close()
        pool.join()
    shown = capfd.readouterr()
    assert 'discarded' not in shown.out + shown.err


def log(path, *lines):
    with open(path, 'a') as f:
        f.write('\n'.join(lines) + '\n')


@pytest.fixture
def watch(tmp_path):
    out = io.StringIO()
    folder = tmp_path / 'worker_logs'
    folder.mkdir()
    w = WorkerWatch(str(folder), out, look.PinnedStatus(), interval=0.05)
    w.out = out
    return w


def test_the_watch_counts_the_batches_the_workers_have_finished(watch):
    watch.expect(3)
    assert watch.begin() is True
    log(os.path.join(watch.folder, 'worker_11.log'), 'Running batch 1 of 7', 'Priors:', 'Sampler time: 120.5 seconds', 'Running batch 2 of 7')
    log(os.path.join(watch.folder, 'worker_12.log'), 'Running batch 3 of 7', 'Sampler time: 99 seconds')
    watch.poll()
    assert (watch.done, watch.total) == (2, 7)
    log(os.path.join(watch.folder, 'worker_11.log'), 'Sampler time: 80 seconds')
    watch.poll()
    assert watch.done == 3                                     # only what was written since the last read
    watch.poll()
    assert watch.done == 3
    watch.end()


def test_the_task_line_says_what_is_done_the_time_and_what_is_left(watch):
    watch.expect(8)
    watch.begin()
    watch.done, watch.total = 14, 40
    watch.began = time.monotonic() - 4323                        # 1:12:03
    text = watch.text()
    assert text.startswith('Sampling batches: 14 of 40 done · 1:12:03 elapsed · about 2:') and text.endswith(' left')
    watch.total = 0
    assert watch.text().startswith('Sampling batches: 14 done · ') and 'left' not in watch.text()
    watch.end()


def test_a_file_of_an_earlier_pool_is_not_counted(watch):
    path = os.path.join(watch.folder, 'worker_old.log')
    log(path, 'Running batch 1 of 2', 'Sampler time: 5 seconds')
    os.utime(path, (time.time() - 100, time.time() - 100))
    watch.expect(2)
    watch.begin()
    watch.poll()
    assert watch.done == 0
    watch.end()


def test_off_a_terminal_a_line_is_printed_at_each_tenth_and_one_at_the_end(watch):
    watch.expect(4)
    watch.begin()
    for k in range(1, 21):
        log(os.path.join(watch.folder, 'worker_1.log'), 'Running batch 1 of 20', 'Sampler time: 1 seconds')
        watch.poll()
        watch._print_progress()
    watch.end()
    lines = watch.out.getvalue().splitlines()
    progress = [l for l in lines if l.startswith('Sampling batches:')]
    assert len(progress) == 10 and progress[0].startswith('Sampling batches: 2 of 20 done') and progress[-1].startswith('Sampling batches: 20 of 20 done')
    assert lines[-1].startswith('Sampled 20 batches in ') and lines[-1].endswith('(4 processes).')


def test_a_pool_that_was_not_announced_is_not_watched(watch):
    assert watch.begin() is False and watch.thread is None


def test_on_a_terminal_the_count_is_a_task_on_the_pinned_line_and_is_removed_at_the_end(tmp_path, monkeypatch):
    from rich.console import Console
    monkeypatch.setattr(look, 'console', Console(file=io.StringIO(), force_terminal=True, width=100, color_system=None))
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.delenv('FIREFLY_PLAIN', raising=False)
    pinned = look.PinnedStatus()
    monkeypatch.setattr(look, 'pinned', pinned)
    folder = tmp_path / 'worker_logs'
    folder.mkdir()
    try:
        with look.pinned_status():
            w = WorkerWatch(str(folder), io.StringIO(), pinned, interval=0.05)
            w.expect(2)
            w.begin()
            assert pinned.text().startswith('Sampling batches:')
            w.end()
            assert pinned.text() != '' and not pinned.text().startswith('Sampling batches:')
    finally:
        pinned.stop()


class FakeResult:
    def __init__(self, fail, value):
        self.fail, self.value = fail, value

    def wait(self, timeout=None):
        return None                          # as multiprocessing's does, ready or not

    def ready(self):
        return True

    def get(self):
        if self.fail:
            raise ValueError('a batch failed')
        return self.value


class FakePool:
    def __init__(self, fail=False):
        self.fail, self.closed, self.terminated = fail, 0, 0

    def map_async(self, f, items):
        return FakeResult(self.fail, [f(i) for i in items] if not self.fail else None)

    def map(self, f, items):
        return self.map_async(f, items).get()

    def close(self):
        self.closed += 1

    def terminate(self):
        self.terminated += 1


class FakeMultiprocessing:
    def __init__(self, fail=False):
        self.calls, self.fail = [], fail

    def Pool(self, *args, **kwargs):
        self.calls.append((args, kwargs))
        return FakePool(self.fail)

    def cpu_count(self):
        return 12


def test_the_proxy_adds_the_initializer_keeps_the_rest_and_forwards_other_names(watch):
    real = FakeMultiprocessing()
    proxy = PoolProxy(real, '/x/worker_logs', watch)
    assert proxy.cpu_count() == 12
    pool = proxy.Pool(8, maxtasksperchild=1000)
    (args, kwargs), = real.calls
    assert args == (8,) and kwargs['maxtasksperchild'] == 1000
    assert kwargs['initializer'] is quiet_worker and kwargs['initargs'] == ('/x/worker_logs',)
    assert pool.map(abs, [-1, -2]) == [1, 2]
    own = lambda: None
    proxy.Pool(2, initializer=own, initargs=())
    assert real.calls[1][1]['initializer'].__name__ == 'quiet_then' and real.calls[1][1]['initargs'] == ('/x/worker_logs', own, ())      # a caller's own initializer is run after ours


def test_a_failed_batch_names_the_folder_of_the_workers_output_and_the_watch_ends(watch):
    proxy = PoolProxy(FakeMultiprocessing(fail=True), '/x/worker_logs', watch)
    watch.expect(2)
    pool = proxy.Pool(2)
    assert watch.thread is not None
    with pytest.raises(ValueError) as e:
        pool.map(abs, [1])
    assert any('/x/worker_logs' in n for n in e.value.__notes__)
    pool.terminate()
    assert watch.thread is None and pool.terminated == 1


def test_only_the_pool_of_the_batches_is_watched_and_close_ends_the_watch(watch):
    proxy = PoolProxy(FakeMultiprocessing(), '/x', watch)
    plain = proxy.Pool(2)                                          # not announced: a dynesty pool, say
    assert watch.thread is None
    plain.close()
    watch.expect(2)
    batches = proxy.Pool(2)
    assert watch.thread is not None
    batches.close()
    assert watch.thread is None


def test_quiet_pools_patches_transitfit_for_the_block_and_puts_it_back(watch):
    import firefly.transitfit.retriever as retriever
    real = retriever.mp
    with quiet_pools('/x', watch):
        assert isinstance(retriever.mp, PoolProxy) and retriever.mp.cpu_count() == real.cpu_count()
    assert retriever.mp is real
    with pytest.raises(KeyError):
        with quiet_pools('/x', watch):
            raise KeyError
    assert retriever.mp is real


# ---------------------------------------------------------------------------------------------------------
# A worker that dies (an out-of-memory kill, a crash in C code): multiprocessing's map waits for ever
# ---------------------------------------------------------------------------------------------------------
def die_on_three(x):
    if x == 3:
        os._exit(1)
    time.sleep(0.1)
    return x


def killed_on_three(x):
    import signal
    if x == 3:
        os.kill(os.getpid(), signal.SIGKILL)
    time.sleep(0.1)
    return x


def fine(x):
    time.sleep(0.05)
    return x * 2


@pytest.mark.skipif('fork' not in multiprocessing.get_all_start_methods(), reason='no fork on this platform')
@pytest.mark.parametrize('task, said', [(die_on_three, 'exited with code 1'), (killed_on_three, 'killed by signal 9 (most likely due to a lack of memory)')])
def test_a_worker_that_dies_ends_the_map_with_an_error_naming_the_folder_instead_of_hanging(tmp_path, watch, task, said):
    proxy = PoolProxy(multiprocessing.get_context('fork'), str(tmp_path / 'worker_logs'), watch)
    pool = proxy.Pool(2)
    began = time.time()
    with pytest.raises(workers.WorkerDied) as e:
        pool.map(task, range(8))
    assert time.time() - began < 30                                       # the plain pool.map would never come back
    assert said in str(e.value) and str(tmp_path / 'worker_logs') in str(e.value) and 'nprocs' in str(e.value)
    assert pool._state == multiprocessing.pool.TERMINATE                   # the survivors are not left running
    pool.terminate()


@pytest.mark.skipif('fork' not in multiprocessing.get_all_start_methods(), reason='no fork on this platform')
def test_a_pool_whose_workers_live_returns_the_results_in_order(tmp_path, watch):
    proxy = PoolProxy(multiprocessing.get_context('fork'), str(tmp_path / 'worker_logs'), watch)
    pool = proxy.Pool(2)
    assert pool.map(fine, range(6)) == [0, 2, 4, 6, 8, 10]
    assert pool.map(fine, [7]) == [14]                                    # and again: the dynesty pool is mapped over and over
    pool.terminate()


# ---------------------------------------------------------------------------------------------------------
# ADR 0048: how far the batches being sampled are
# ---------------------------------------------------------------------------------------------------------
def state(folder, pid, n, total, seconds_ago):
    import json
    with open(os.path.join(folder, f'progress_{pid}.json'), 'w') as f:
        json.dump({'n': n, 'total': total, 'began': time.time() - seconds_ago}, f)


def test_the_line_shows_how_far_the_running_batches_are_before_any_has_finished(watch):
    """KELT-11 b's five batches ran together: the first line came after 31 minutes."""
    watch.expect(5)
    watch.begin()
    for k, n in enumerate((4100, 5000, 6200, 7400, 8300)):
        log(os.path.join(watch.folder, f'worker_{k}.log'), f'Running batch {k + 1} of 5')
        state(watch.folder, k, n, 10000, 600)
    watch.poll()
    text = watch.text()
    assert text.startswith('Sampling batches: 0 of 5 done, 5 at 41-83% · 0:00 · about 14:')      # the slowest: 600 s x 59/41
    assert len(text) + 6 <= 80
    watch.end()
    assert not [n for n in os.listdir(watch.folder) if n.startswith('progress_')]          # also the file of a worker that was killed


def test_a_state_that_is_old_half_written_or_not_ours_is_left_out(watch):
    state(watch.folder, 1, 50, 100, 5)
    watch.expect(2)
    watch.begin()                                        # an earlier pool's state is removed
    for name, text in (('progress_2.json', '{"n": 5'), ('progress_3.json', '[]'), ('progress_4.json', '{"n": "x", "total": 1, "began": 0}'), ('progress_5.json.part', '{}')):
        with open(os.path.join(watch.folder, name), 'w') as f:
            f.write(text)
    watch.poll()
    assert watch.running == [] and watch.text().startswith('Sampling batches: 0 done · ')
    state(watch.folder, 7, 300, 400, 5)
    os.utime(os.path.join(watch.folder, 'progress_7.json'), (time.time() - 100,) * 2)      # one that turns up from before this pool
    watch.poll()
    assert watch.running == []
    state(watch.folder, 6, 300, None, 5)                 # a sampler that cannot say yet
    log(os.path.join(watch.folder, 'worker_6.log'), 'Running batch 1 of 2')
    watch.poll()
    assert watch.text().startswith('Sampling batches: 0 of 2 done, 1 running (300 it) · 0:0') and 'left' not in watch.text()
    watch.end()


def test_a_log_gets_a_line_when_none_has_come_for_the_heartbeat(watch):
    from firefly.console.sampling import HEARTBEAT
    watch.expect(5)
    watch.begin()
    log(os.path.join(watch.folder, 'worker_1.log'), 'Running batch 1 of 5')
    state(watch.folder, 1, 2500, 10000, 700)
    watch.poll()
    watch._print_progress()
    assert watch.out.getvalue() == ''
    watch.spoke -= HEARTBEAT
    watch._print_progress()
    watch._print_progress()                              # once, not at every poll from then on
    lines = watch.out.getvalue().splitlines()
    assert len(lines) == 1 and lines[0].startswith('Sampling batches: 0 of 5 done, 1 at 25%, ') and lines[0].endswith(', 5 processes.')
    watch.end()


def slow_batch(k):
    """What a worker does for a batch, with a real nested sampler: its bar is the one the initializer set."""
    import dynesty
    import numpy as np
    from firefly.console import sampling
    sampling.WRITE_EVERY = 0.1          # of 2 s: a batch wrote one estimate, 7% past the half where they start, so a machine 8% slower saw none
    print(f'Running batch {k + 1} of 2')
    sampler = dynesty.NestedSampler(lambda x: -0.5 * np.sum(x ** 2) * 1e4, lambda u: 10 * u - 5, 4, nlive=300, rstate=np.random.default_rng(k))
    start = time.time()
    sampler.run_nested(dlogz=0.1)
    import dynesty.utils as du
    print(f'Sampler time: {time.time() - start} seconds')
    return type(du.tqdm.tqdm).__name__, float(sampler.results.logz[-1])


@pytest.mark.parametrize('method', ['spawn', 'fork'])
def test_a_real_sampler_in_a_worker_reports_its_state_while_it_runs(tmp_path, method, monkeypatch):
    import multiprocessing
    from firefly.console import sampling
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip(f'no {method} on this platform')
    monkeypatch.setenv('TQDM_DISABLE', '1')
    folder = str(tmp_path / 'worker_logs')
    os.makedirs(folder)
    w = WorkerWatch(folder, io.StringIO(), look.PinnedStatus(), interval=0.05)
    pool = PoolProxy(multiprocessing.get_context(method), folder, w)
    w.expect(2)
    made = pool.Pool(2)
    job = made.map_async(slow_batch, range(2), chunksize=1)
    seen = []
    while not job.ready():
        seen += [s for s in w.running if s['total']]
        time.sleep(0.02)
    results = job.get()
    made.close()
    made.join()
    assert [r[0] for r in results] == ['partial'] * 2
    assert seen and all(0 < s['n'] <= s['total'] * 1.5 for s in seen)
    assert w.done == 2 and len(w.durations) == 2 and sampling.state_files(folder) == []


def test_the_bar_of_a_worker_does_not_change_the_samples_and_gives_up_quietly_where_it_cannot_write(tmp_path):
    import types
    import dynesty
    import dynesty.utils as du
    import numpy as np
    from firefly.console.sampling import WorkerBar

    def run(progress):
        s = dynesty.NestedSampler(lambda x: -0.5 * np.sum(x ** 2), lambda u: 10 * u - 5, 2, nlive=60, rstate=np.random.default_rng(3))
        s.run_nested(dlogz=0.5, print_progress=progress)
        return s.results.samples
    import functools
    plain = run(False)
    kept = du.tqdm
    try:
        for path in (tmp_path / 'progress_1.json', tmp_path / 'no' / 'such' / 'progress_1.json'):
            du.tqdm = types.SimpleNamespace(tqdm=functools.partial(WorkerBar, str(path)))
            assert np.array_equal(run(True), plain)
    finally:
        du.tqdm = kept
    assert os.listdir(tmp_path) == []
