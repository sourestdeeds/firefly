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

The same proxy also sets up what a worker process needs, so that the user does not have to (ADR 0044): for the life of a pool the
parent's `spawn.get_preparation_data` leaves out the import of the user's own script (so that a script without
`if __name__ == '__main__':` is not run again in every worker), and the BLAS thread variables are set to 1 for the workers unless the
user set them (a forked worker also limits its threads when it starts).
"""
import concurrent.futures
import contextlib
import os
import re
import sys
import threading
import time
from concurrent.futures.process import BrokenProcessPool

from ..utils.slots import share_the_sampler
from .messages import batches_text, clock
from .sampling import HEARTBEAT, WorkerBar, forget, fraction, read_states, state_files, time_left
from .telling import tell

BATCH = re.compile(r'Running batch (\d+) of (\d+)')
SAMPLED = re.compile(r'^Sampler time:\s*([\d.eE+-]*)')


def quiet_worker(folder):
    '''
    The initializer of a worker process: its output goes to `<folder>/worker_<pid>.log` (line buffered, so that the parent sees
    a batch finish at once). `sys.stdout`, `sys.stderr` and file descriptors 1 and 2 all point there, so that C-level writes and
    warnings are caught too. If the folder cannot be written the output is discarded, and the fit goes on.

    It never raises: a pool whose initializer fails starts its workers again for ever, and the fit hangs.
    '''
    try:
        from threadpoolctl import threadpool_limits
        threadpool_limits(limits=1)         # a forked worker has loaded its BLAS already: the variables cannot reach it
    except Exception:
        pass
    try:
        import firefly.console as console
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
        # the state of this worker's sampler goes to a file that the parent reads (ADR 0048)
        import functools
        import types
        import dynesty.utils as dynesty_utils
        dynesty_utils.tqdm = types.SimpleNamespace(
            tqdm=functools.partial(WorkerBar, os.path.join(folder, f'progress_{os.getpid()}.json')))
    except Exception:
        pass
    try:
        share_the_sampler()                 # a planet of a queue asks for a core before each batch (ADR 0069)
    except Exception as e:
        print(f'This worker does not share its core ({type(e).__name__}: {e}).')
    try:
        from ..transitfit import retriever          # a worker can make workers of its own (ADR 0092): they are set up as it was
        hook(retriever, folder, _Unwatched(), WorkerGuards())
        from ..guided import install
        install(retriever)                          # a guided run is guided in every process (ADR 0096)
    except Exception as e:
        print(f'The processes of this worker are not set up ({type(e).__name__}: {e}).')


def quiet_then(folder, initializer, initargs):
    '''`quiet_worker`, then the initializer which TransitFit gave its own pool (ADR 0092).'''
    quiet_worker(folder)
    initializer(*initargs)


class _Unwatched:
    '''The watch of a pool made inside a worker: the parent counts the batches from the log files, so there is nothing to do.'''
    folder = None

    def begin(self):
        return False

    def end(self):
        pass


def quiet_executor(folder, watch, guards):
    '''
    What TransitFit gets as `ProcessPoolExecutor` (SPEARNET pull request 11, ADR 0092): its workers are quiet, it is watched if it is the
    pool of the batches, and a worker which is killed is reported as for a pool.
    '''
    class Executor(concurrent.futures.ProcessPoolExecutor):
        def __init__(self, max_workers=None):
            guards.enter()
            super().__init__(max_workers=max_workers, initializer=quiet_worker, initargs=(folder,))
            self._released, self._watched = False, watch.begin()

        def _waited(self, futures):
            procs = list((self._processes or {}).values())          # as made: a broken executor forgets them
            try:
                return [f.result() for f in futures]
            except BrokenProcessPool as e:
                for p in procs:
                    p.join(timeout=5)
                gone = [p for p in procs if p.exitcode not in (None, 0, -15)] or [p for p in procs if p.exitcode not in (None, 0)]
                if gone:                                            # -15 is the executor ending the others
                    raise WorkerDied(gone, folder) from e
                raise
            except Exception as e:
                e.add_note(f'The output of each process is saved in {folder}')
                raise

        def map(self, fn, *iterables):
            futures = [self.submit(fn, *args) for args in zip(*iterables)]      # one for each batch of a filter
            if self._watched:
                watch.add_batches(len(futures))
            return self._waited(futures)

        def submit(self, fn, /, *args, **kwargs):
            future = super().submit(fn, *args, **kwargs)
            if self._watched and 'batches' in kwargs:                       # one filter of several, with its batches
                watch.add_batches(len(kwargs['batches']))
            result, procs = future.result, list((self._processes or {}).values())

            def reported(timeout=None):
                try:
                    return result(timeout)
                except BrokenProcessPool as e:
                    for p in procs:
                        p.join(timeout=5)
                    gone = [p for p in procs if p.exitcode not in (None, 0, -15)]
                    if gone:
                        raise WorkerDied(gone, folder) from e
                    raise
            future.result = reported
            return future

        def shutdown(self, *args, **kwargs):
            try:
                super().shutdown(*args, **kwargs)
            finally:
                if not self._released:
                    self._released = True
                    guards.exit()
                    if self._watched:
                        watch.end()
    return Executor


def hook(retriever, folder, watch, guards):
    '''Point TransitFit's `mp` and `ProcessPoolExecutor` at quiet, watched ones. Returns a function which puts them back.'''
    real_mp, real_executor = retriever.mp, getattr(retriever, 'ProcessPoolExecutor', None)
    if isinstance(real_mp, PoolProxy):                              # a forked worker has its parent's already
        real_mp = real_mp._real
    retriever.mp = PoolProxy(real_mp, folder, watch, guards)
    retriever.ProcessPoolExecutor = quiet_executor(folder, watch, guards)

    def undo():
        retriever.mp, retriever.ProcessPoolExecutor = real_mp, real_executor
    return undo


class WorkerWatch:
    '''
    Counts the batches the workers have done by reading their log files, and how far the others are from the state files of their
    samplers (ADR 0048), and shows it: on the pinned status line on a terminal, or off one as a line at every tenth of the batches
    and at least every HEARTBEAT seconds. `expect(n)` is called when TransitFit announces a pool of `n` processes, `begin()`
    when the pool is made and `end()` when it is closed.
    '''

    def __init__(self, folder, target, pinned_status, interval=1.0):
        self.folder, self.target, self.pinned, self.interval = folder, target, pinned_status, interval
        self.processes = 0
        self.thread, self.stopping, self.entry = None, threading.Event(), None
        self.done = self.total = self.given = 0
        self.began = 0.0
        self.offsets, self.printed = {}, 0
        self.durations, self.running = [], []       # seconds of each finished batch; the states of those being sampled
        self.spoke = 0.0                            # when a line was last printed
        self._expected = 0

    def expect(self, processes):
        '''TransitFit said it is about to make a pool of `processes` workers for the batches.'''
        self._expected = int(processes)

    def begin(self):
        '''The pool has been made: start counting if it is the pool of the batches. Returns True if it is.'''
        if not self._expected:
            return False
        self.processes, self._expected = self._expected, 0
        self.done = self.total = self.printed = self.given = 0
        self.offsets = {}
        self.durations, self.running = [], []
        self.began = self.spoke = time.monotonic()
        self.since = time.time() - 1.0
        self.forget_states()
        self.stopping.clear()
        if self.pinned.running:
            self.entry = [self.text]
            self.pinned.stack.append(self.entry)
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()
        return True

    def add_batches(self, n):
        '''
        `n` more batches are to be sampled, as the parent knows from what it hands out. With several filters side by side (ADR 0092) each
        log counts its own filter only, so the total is then this sum and not what a log says.
        '''
        self.given += n
        self.total = self.given

    def _run(self):
        while not self.stopping.wait(self.interval):
            self.poll()
            tell(self.text)
            if not self.pinned.running:
                self._print_progress()

    def forget_states(self):
        '''Remove the state files of samplers that are gone: a killed worker leaves its own.'''
        for path in state_files(self.folder):
            forget(path)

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
                    if not self.given:
                        self.total = int(m[2])
                elif m := SAMPLED.match(line):
                    self.done += 1
                    try:
                        self.durations.append(float(m[1]))
                    except ValueError:
                        pass
        self.running = read_states(self.folder, self.since)

    def left(self):
        '''About how many seconds are left (time_left), or None.'''
        if not self.total or self.done >= self.total:
            return None
        waiting = max(self.total - self.done - len(self.running), 0)
        estimate = time_left(self.running, waiting, self.durations, self.processes, time.time())
        if estimate is None and self.done:              # no sampler's state to go on: from the batches done so far
            estimate = (time.monotonic() - self.began) * (self.total - self.done) / self.done
        return estimate

    def parts(self):
        return batches_text(self.done, self.total, [fraction(s) for s in self.running],
                            time.monotonic() - self.began, self.left(), max([s['n'] for s in self.running], default=0))

    def text(self):
        '''The task's line: batches done, how far the running ones are, the time it has taken and an estimate of what is left.'''
        text = ' · '.join(self.parts())
        return text.replace(' elapsed', '') if self.running else text          # 80 columns with the firefly in front

    def _print_progress(self):
        '''Off a terminal: a line each time another tenth of the batches (at least one) is done, or HEARTBEAT seconds have gone by without one.'''
        step = max(self.total // 10, 1) if self.total else 10
        now = time.monotonic()
        if self.done - self.printed >= step or now - self.spoke >= HEARTBEAT:
            self.printed, self.spoke = self.done, now
            self.target.write(', '.join(self.parts()) + f', {self.processes} processes.\n')

    def end(self):
        '''The pool is closed: stop counting, take the task off the line and leave one line saying what was done.'''
        if self.thread is None:
            return
        self.stopping.set()
        self.thread.join(5)
        self.thread = None
        self.poll()
        self.forget_states()
        if self.entry is not None and self.entry in self.pinned.stack:
            self.pinned.stack.remove(self.entry)
        self.entry = None
        self.target.write(f'Sampled {self.done}{" of " + str(self.total) if self.total and self.total != self.done else ""} batches '
                          f'in {clock(time.monotonic() - self.began)} ({self.processes} processes).\n')


class WorkerDied(RuntimeError):
    '''A worker process of a pool ended abruptly while the batches were being sampled.'''

    def __init__(self, processes, folder):
        what = []
        for p in processes:
            code = p.exitcode
            what.append(f'process {p.pid} was killed by signal {-code}' + (' (most likely due to a lack of memory)' if code == -9 else '')
                        if code < 0 else f'process {p.pid} exited with code {code}')
        super().__init__(f'One of the processes ended during the fit: {"; ".join(what)}. The fit cannot continue without it. Try using fewer processes (nprocs) or live points (nlive). '
                         f'The output of each process is saved in {folder}.')


BLAS_VARIABLES = ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')     # the last is Apple's Accelerate


def defined_in_main(models):
    '''
    True if a detrending model in `models` (TransitFit's `detrending_list`, which holds strings, numbers and, for a custom model, the
    function or object) is defined in the user's `__main__`. A worker that did not import that script could not unpickle it.
    '''
    if isinstance(models, (list, tuple)):
        return any(defined_in_main(m) for m in models)
    if isinstance(models, (str, bytes, int, float, bool, type(None))):
        return False
    return getattr(models, '__module__', None) == '__main__' or getattr(type(models), '__module__', None) == '__main__'


class WorkerGuards:
    '''
    What a pool of worker processes needs and the user used to be asked to do (ADR 0044), in force from the first pool made until the last
    is closed or terminated, and then undone:
    - `multiprocessing.spawn.get_preparation_data` leaves out `init_main_from_name` and `init_main_from_path`, so that a spawned worker
      does not import the user's script (and so need no `if __name__ == '__main__':` in it). Not done if `keep_main`, which is for a
      detrending model defined in that script;
    - the BLAS thread variables the user did not set are set to 1, which a spawned worker reads when it imports numpy.
    '''

    def __init__(self, keep_main=False):
        self.keep_main = keep_main
        self.depth = 0
        self.set_variables = []
        self.original = None

    def enter(self):
        if self.depth == 0:
            for name in BLAS_VARIABLES:
                if name not in os.environ:
                    os.environ[name] = '1'
                    self.set_variables.append(name)
            if not self.keep_main:
                try:
                    from multiprocessing import spawn
                    original = spawn.get_preparation_data

                    def without_main(name):
                        data = original(name)
                        data.pop('init_main_from_name', None)
                        data.pop('init_main_from_path', None)
                        return data
                    self.original, spawn.get_preparation_data = original, without_main
                except (ImportError, AttributeError):
                    self.original = None
        self.depth += 1

    def exit(self):
        self.depth = max(self.depth - 1, 0)
        if self.depth == 0:
            self.release()

    def release(self):
        '''Undo everything now, whatever the depth.'''
        self.depth = 0
        for name in self.set_variables:
            os.environ.pop(name, None)
        self.set_variables = []
        if self.original is not None:
            from multiprocessing import spawn
            spawn.get_preparation_data = self.original
            self.original = None


class PoolProxy:
    '''
    Stands in for the `multiprocessing` module inside `transitfit.retriever`: everything is the real module's except `Pool`, which gets
    `quiet_worker` as its initializer (unless the caller gave one), is watched if it is the pool of the batches, and says where the
    workers' output is if a batch fails.
    '''

    def __init__(self, real, folder, watch, guards=None):
        self._real, self._folder, self._watch = real, folder, watch
        self._guards = guards or WorkerGuards()

    def __getattr__(self, name):
        return getattr(self._real, name)

    def get_context(self, method=None):
        '''
        This proxy, whatever start method was asked for: SPEARNET pull request 13 asks for `fork`, which is not safe on macOS and would
        pass by the quiet, watched pools. The platform's own method is used, as before (ADR 0092).
        '''
        return self

    def Pool(self, *args, **kwargs):
        if 'initializer' not in kwargs:
            kwargs['initializer'], kwargs['initargs'] = quiet_worker, (self._folder,)
        else:
            kwargs['initializer'], kwargs['initargs'] = quiet_then, (self._folder, kwargs['initializer'], tuple(kwargs.get('initargs', ())))
        self._guards.enter()
        try:
            pool = self._real.Pool(*args, **kwargs)
        except BaseException:
            self._guards.exit()
            raise
        released = []

        def release():                                    # once for each pool, whichever of close and terminate comes
            if not released:
                released.append(True)
                self._guards.exit()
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
                e.add_note(f'The output of each process is saved in {folder}')
                raise

        def closing():
            try:
                return close()
            finally:
                release()
                if watched:
                    self._watch.end()

        def terminating():
            try:
                return terminate()
            finally:
                release()
                if watched:
                    self._watch.end()
        pool.map, pool.close, pool.terminate = mapping, closing, terminating
        return pool


@contextlib.contextmanager
def quiet_pools(folder, watch, keep_main=False):
    '''For the length of the block TransitFit's `mp.Pool` makes quiet, watched pools (see PoolProxy). Nothing is changed if TransitFit is not there.'''
    try:
        from ..transitfit import retriever
    except ImportError:
        yield
        return
    guards = WorkerGuards(keep_main)
    share_the_sampler()
    undo = hook(retriever, folder, watch, guards)
    try:
        yield
    finally:
        undo()
        guards.release()                    # also if a pool was never closed
        watch.end()
