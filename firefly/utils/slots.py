"""
Locks between processes: the cores that the planets of a queue share (ADR 0069), and a file that several of them write.

A slot is a file and holding it is a lock on that file (`flock`), which the system gives back when the process that holds it ends, however it ends. Nothing here is needed, or done, for a single fit.
"""
import contextlib
import json
import os
import random
import time

try:
    import fcntl
except ImportError:                 # Windows has no flock: planets cannot share there
    fcntl = None

SHARED = 'FIREFLY_SLOTS'            # what a queue tells the processes of its planets: {"folder": ..., "cores": ..., "job": ...}
WAIT = 0.3                          # seconds between two looks for a free core


@contextlib.contextmanager
def locked(path):
    '''Hold the lock on the file `path` for the length of the block, waiting for it if another process has it. Without flock the block runs unlocked.'''
    if fcntl is None:
        yield
        return
    with open(path, 'a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


class Slots:
    '''`cores` slots in `folder`, which is made. `job` names the planet that asks, so that the queue can see that it has begun to sample.'''

    def __init__(self, folder, cores, job=''):
        self.folder, self.cores, self.job = folder, int(cores), str(job)
        os.makedirs(folder, exist_ok=True)

    @classmethod
    def shared(cls):
        '''The slots of the queue this process belongs to, or None.'''
        try:
            told = json.loads(os.environ[SHARED])
            return cls(told['folder'], told['cores'], told['job'])
        except (KeyError, ValueError, TypeError):
            return None

    def environment(self):
        '''The environment variable that hands these slots to another process, as a dict.'''
        return {SHARED: json.dumps(dict(folder=os.path.abspath(self.folder), cores=self.cores, job=self.job))}

    def path(self, name):
        return os.path.join(self.folder, name)

    def grab(self, most):
        '''Up to `most` slots that are free now, as a list of open files, without waiting.'''
        held = []
        for n in random.sample(range(self.cores), self.cores):
            if len(held) == most:
                break
            f = open(self.path(f'slot_{n}'), 'a')
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                held.append(f)
            except OSError:
                f.close()
        return held

    @staticmethod
    def give_back(held):
        for f in held:
            fcntl.flock(f, fcntl.LOCK_UN)       # said, not left to the closing: a forked child can have the same file open
            f.close()

    @contextlib.contextmanager
    def take(self, most=1):
        '''Wait for a free slot, take as many as are free then, up to `most`, and give them back after the block, which gets their number.'''
        ask, held = self.path(f'ask_{os.getpid()}'), self.grab(most)
        try:
            if not held:
                open(ask, 'w').close()
            while not held:
                time.sleep(WAIT * (0.5 + random.random()))
                held = self.grab(most)
        finally:
            with contextlib.suppress(OSError):
                os.remove(ask)
        open(self.path(f'began_{self.job}'), 'w').close()
        try:
            yield len(held)
        finally:
            self.give_back(held)

    # --- what the queue asks -----------------------------------------------------------------------------------------------------------

    def free(self):
        '''
        How many slots nobody holds at this moment. The lock that tries a slot is a shared one, so two that count at the same time do not count each other, and is given back before the next slot is tried, so a
        planet that asks for several cores meanwhile misses one at most.
        '''
        free = 0
        for n in range(self.cores):
            with open(self.path(f'slot_{n}'), 'a') as f, contextlib.suppress(OSError):
                fcntl.flock(f, fcntl.LOCK_SH | fcntl.LOCK_NB)
                free += 1
                fcntl.flock(f, fcntl.LOCK_UN)
        return free

    def asking(self):
        '''Whether a living process waits for a slot.'''
        for name in os.listdir(self.folder):
            if name.startswith('ask_'):
                try:
                    os.kill(int(name[4:]), 0)
                    return True
                except ProcessLookupError:          # ended while it waited
                    with contextlib.suppress(OSError):
                        os.remove(self.path(name))
                except (PermissionError, ValueError):
                    pass
        return False

    def begun(self, job):
        '''Whether the planet `job` has begun to sample.'''
        return os.path.exists(self.path(f'began_{job}'))

    def clear(self):
        '''Forget who began and who asked, before a queue starts. The slots themselves are free unless somebody lives who holds them.'''
        for name in os.listdir(self.folder):
            if name.startswith(('ask_', 'began_')):
                with contextlib.suppress(OSError):
                    os.remove(self.path(name))


def share_the_sampler():
    '''
    Make TransitFit ask for a core before it samples a batch, in this process, if a queue shares its cores with it; nothing otherwise. A batch in a worker gets one. The last stage, which has one batch and
    was to have all processes, gets those that are free when it begins.
    '''
    slots = Slots.shared()
    if slots is None or fcntl is None:
        return
    from ..transitfit.retriever import Retriever
    original = Retriever._run_dynesty
    if getattr(original, 'asks', False):            # a forked worker has it from its parent
        return

    def asking(self, *args, **kwargs):
        wanted = getattr(self, 'dynesty_procs', 1) or 1
        with slots.take(max(int(wanted), 1)) as cores:
            self.dynesty_procs = cores if wanted > 1 else wanted
            try:
                return original(self, *args, **kwargs)
            finally:
                self.dynesty_procs = wanted
    asking.asks = True
    Retriever._run_dynesty = asking
