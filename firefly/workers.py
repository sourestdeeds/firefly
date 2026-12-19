"""
Quiet worker processes (ADR 0038).

With `nprocs` above 1 TransitFit samples its batches in a pool of worker processes, and every worker printed straight to the
terminal: about 45 lines for each of 40 batches in one real fit (TransitFit's priors block, "Extracting results dict", the
dynesty warning, ...). Here the pool is made with an initializer that sends a worker's output to its own file,
`<planet folder>/worker_logs/worker_<pid>.log`, and the parent reads those files once a second to say how many batches are done.

TransitFit makes its pools in `transitfit.retriever` as `mp.Pool(...)`, where `mp` is the module `multiprocessing`. For the length
of the fit that name is a proxy (`PoolProxy`) that adds the initializer; a pool is patched where TransitFit looks it up, as Firefly
already does for dynesty's tqdm. `quiet_worker` is a top-level function so that it can be pickled for a spawned worker, and it
runs in the child under fork too, which an import-time hook would not.
"""
import contextlib
import os
import re
import sys
import threading
import time

BATCH = re.compile(r'Running batch (\d+) of (\d+)')
SAMPLED = re.compile(r'^Sampler time:')


def quiet_worker(folder):
    '''
    The initializer of a worker process: its output goes to `<folder>/worker_<pid>.log` (line buffered, so that the parent sees
    a batch finish at once). `sys.stdout`, `sys.stderr` and file descriptors 1 and 2 all point there, so that C-level writes and
    warnings are caught too. If the folder cannot be written the output is discarded, and the fit goes on.

    It never raises: a pool whose initializer fails starts its workers again for ever, and the fit hangs.
    '''
    try:
        from . import console
        console.pinned.forked()             # under fork the child inherited the parent's display: it is not this process's
        try:
            os.makedirs(folder, exist_ok=True)
            log = open(os.path.join(folder, f'worker_{os.getpid()}.log'), 'a', buffering=1)
        except OSError:
            log = open(os.devnull, 'w')
        sys.stdout, sys.stderr = log, log
        for fd in (1, 2):
            try:
                os.dup2(log.fileno(), fd)
            except OSError:
                pass
    except Exception:
        pass


class WorkerWatch:
    '''
    Counts the batches the workers have done by reading their log files, and shows it: on the pinned status line on a terminal, or as
    a line at every tenth of the batches off one. `expect(n)` is called when TransitFit announces a pool of `n` processes, `begin()`
    when the pool is made and `end()` when it is closed.
    '''

    def __init__(self, folder, target, pinned_status, interval=1.0):
        self.folder, self.target, self.pinned, self.interval = folder, target, pinned_status, interval
        self.processes = 0
        self.thread, self.stopping, self.entry = None, threading.Event(), None
        self.done = self.total = 0
        self.began = 0.0
        self.offsets, self.printed = {}, 0
        self._expected = 0

    def expect(self, processes):
        '''TransitFit said it is about to make a pool of `processes` workers for the batches.'''
        self._expected = int(processes)

    def begin(self):
        '''The pool has been made: start counting if it is the pool of the batches. Returns True if it is.'''
        if not self._expected:
            return False
        self.processes, self._expected = self._expected, 0
        self.done = self.total = self.printed = 0
        self.offsets = {}
        self.began = time.monotonic()
        self.since = time.time() - 1.0
        self.stopping.clear()
        if self.pinned.running:
            self.entry = [self.text]
            self.pinned.stack.append(self.entry)
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()
        return True

    def _run(self):
        while not self.stopping.wait(self.interval):
            self.poll()
            if not self.pinned.running:
                self._print_tenths()

    def poll(self):
        '''Read what the workers have written since the last time and update the counts.'''
        try:
            names = [n for n in os.listdir(self.folder) if n.startswith('worker_') and n.endswith('.log')]
        except OSError:
            return
        for name in names:
            path = os.path.join(self.folder, name)
            try:
                if os.path.getmtime(path) < self.since:
                    continue                          # a file of an earlier pool
                with open(path) as f:
                    f.seek(self.offsets.get(path, 0))
                    new = f.read()
                    self.offsets[path] = f.tell()
            except OSError:
                continue
            for line in new.splitlines():
                m = BATCH.search(line)
                if m:
                    self.total = int(m[2])
                elif SAMPLED.match(line):
                    self.done += 1

    def text(self):
        '''The task's line: batches done, the time it has taken, an estimate of what is left (once one is done) and the workers.'''
        elapsed = time.monotonic() - self.began
        of = f' of {self.total}' if self.total else ''
        parts = [f'Sampling batches: {self.done}{of} done', f'{clock(elapsed)} elapsed']
        if self.done and self.total and self.done < self.total:
            parts.append(f'about {clock(elapsed * (self.total - self.done) / self.done)} left')
        parts.append(f'{self.processes} processes')
        return ' · '.join(parts)

    def _print_tenths(self):
        '''Off a terminal: one line each time another tenth of the batches (at least one) has been done.'''
        step = max(self.total // 10, 1) if self.total else 10
        if self.done - self.printed >= step:
            self.printed = self.done
            of = f' of {self.total}' if self.total else ''
            self.target.write(f'Sampling batches: {self.done}{of} done, {clock(time.monotonic() - self.began)} elapsed, '
                              f'{self.processes} processes.\n')

    def end(self):
        '''The pool is closed: stop counting, take the task off the line and leave one line saying what was done.'''
        if self.thread is None:
            return
        self.stopping.set()
        self.thread.join(5)
        self.thread = None
        self.poll()
        if self.entry is not None and self.entry in self.pinned.stack:
            self.pinned.stack.remove(self.entry)
        self.entry = None
        self.target.write(f'Sampled {self.done}{" of " + str(self.total) if self.total and self.total != self.done else ""} batches '
                          f'in {clock(time.monotonic() - self.began)} ({self.processes} processes).\n')


def clock(seconds):
    '''73 -> "1:13", 4000 -> "1:06:40".'''
    seconds = int(max(seconds, 0))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f'{hours}:{minutes:02d}:{secs:02d}' if hours else f'{minutes}:{secs:02d}'


class WorkerDied(RuntimeError):
    '''A worker process of a pool ended abruptly while the batches were being sampled.'''

    def __init__(self, processes, folder):
        what = []
        for p in processes:
            code = p.exitcode
            what.append(f'process {p.pid} was killed by signal {-code}' + (' (the usual sign of running out of memory)' if code == -9 else '')
                        if code < 0 else f'process {p.pid} exited with code {code}')
        super().__init__(f'A worker died while sampling: {"; ".join(what)}. The batch it held is lost, so the fit cannot finish; '
                         f'fewer processes (nprocs) or fewer live points may fit in the memory. What the workers printed is in {folder}.')


class PoolProxy:
    '''
    Stands in for the `multiprocessing` module inside `transitfit.retriever`: everything is the real module's except `Pool`, which gets
    `quiet_worker` as its initializer (unless the caller gave one), is watched if it is the pool of the batches, and says where the
    workers' output is if a batch fails.
    '''

    def __init__(self, real, folder, watch):
        self._real, self._folder, self._watch = real, folder, watch

    def __getattr__(self, name):
        return getattr(self._real, name)

    def Pool(self, *args, **kwargs):
        if 'initializer' not in kwargs:
            kwargs['initializer'], kwargs['initargs'] = quiet_worker, (self._folder,)
        pool = self._real.Pool(*args, **kwargs)
        watched = self._watch.begin()
        folder, map_, close, terminate = self._folder, pool.map, pool.close, pool.terminate

        procs = list(getattr(pool, '_pool', []))          # the workers as made; the pool replaces one that dies, and a dead one's exit code stays

        def died():
            return [p for p in procs if p.exitcode not in (None, 0)]

        def mapping(*a, **k):
            # pool.map waits for ever if a worker is killed (an out-of-memory kill, a crash in C code): the task is lost and nobody says.
            # Waiting a second at a time lets the parent look at the workers between waits.
            try:
                result = pool.map_async(*a, **k)
                while True:
                    result.wait(1.0)                           # returns None whether or not it is ready: ask
                    if result.ready():
                        break
                    gone = died()
                    if gone:
                        raise WorkerDied(gone, folder)
                return result.get()
            except WorkerDied:
                terminate()
                raise
            except Exception as e:
                e.add_note(f'The output of the worker processes is in {folder}')
                raise

        def closing():
            try:
                return close()
            finally:
                if watched:
                    self._watch.end()

        def terminating():
            try:
                return terminate()
            finally:
                if watched:
                    self._watch.end()
        pool.map, pool.close, pool.terminate = mapping, closing, terminating
        return pool


@contextlib.contextmanager
def quiet_pools(folder, watch):
    '''For the length of the block TransitFit's `mp.Pool` makes quiet, watched pools (see PoolProxy). Nothing is changed if TransitFit is not there.'''
    try:
        import transitfit.retriever as retriever
    except ImportError:
        yield
        return
    real = retriever.mp
    retriever.mp = PoolProxy(real, folder, watch)
    try:
        yield
    finally:
        retriever.mp = real
        watch.end()
