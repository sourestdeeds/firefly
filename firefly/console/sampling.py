"""
How far a fit is (ADR 0048): an estimate of what is left of a nested-sampling batch, the bar a worker process gives dynesty, which
writes its state to a file for the parent to read, and where in the fit a single process is. It prints nothing and has no state of its
own, and imports nothing from Firefly, so that a spawned worker can use it cheaply.
"""
import heapq
import json
import math
import os
import re
import statistics
import time

DLOGZ = re.compile(r'\bdlogz:\s*(inf|[-\d.eE+]+)\s*>\s*([-\d.eE+]+)')
WINDOW = 0.5             # the share of the iterations done that the straight line is fitted to (chosen in ADR 0048)
RECENT = 0.1             # and the share over which the sampler's own estimate is averaged
FIRST_SHOWN = 0.5        # no estimate below this fraction of its own total: too early to mean anything (ADR 0048)
POINTS = 400             # points kept of a batch's trajectory; every other one is dropped when there are more
HEARTBEAT = 600.0        # seconds without a line in a log before one is written
WRITE_EVERY = 2.0        # seconds between two writes of a worker's state


class Trajectory:
    '''
    The dlogz of one run of the sampler against its iterations, and from it the total number of iterations to expect. ln(dlogz) falls
    about linearly with the iteration in static nested sampling. A straight line through the last WINDOW of the run, followed to the goal,
    comes out high, because it includes the steps up when a new best point is found; dynesty does the same through its last ten iterations, which
    misses them, comes out low and jumps about. The geometric mean of the line's total and the median of dynesty's recent ones is used.
    '''

    def __init__(self):
        self.points, self.goal, self.step, self.next = [], None, 20, 0
        self._cached = (None, None)

    def add(self, n, postfix, theirs=None):
        '''
        Iteration `n`, the bar's postfix string ("... | dlogz: 651.1 > 0.8") and dynesty's own estimate of the total (or None), read only
        every so many iterations.
        '''
        if n < self.next:
            return
        self.next = n + self.step
        m = DLOGZ.search(postfix)
        if not m:
            return
        try:
            value, goal = float(m[1]), float(m[2])
        except ValueError:
            return
        if goal > 0 and value > 0 and math.isfinite(value):
            self.goal = goal
            self.points.append((n, math.log(value), theirs))
            if len(self.points) > POINTS:
                self.points, self.step = self.points[::2], self.step * 2

    def total(self):
        '''The iterations to expect in all (an int), or None while there is too little to say (see FIRST_SHOWN).'''
        points = self.points                 # one reference: the display thread reads while the sampler adds
        if not points or self.goal is None:
            return None
        last = points[-1][0]
        if self._cached[0] == last:
            return self._cached[1]
        total = self._fit(points, last)
        self._cached = (last, total)
        return total

    def _fit(self, points, last):
        use = [p for p in points if p[0] >= last * (1 - WINDOW)]
        if len(use) < 10:
            return None
        mean_n = sum(p[0] for p in use) / len(use)
        mean_y = sum(p[1] for p in use) / len(use)
        spread = sum((p[0] - mean_n) ** 2 for p in use)
        slope = sum((p[0] - mean_n) * (p[1] - mean_y) for p in use) / spread if spread else 0
        if slope >= 0:
            return None
        total = last + max((math.log(self.goal) - use[-1][1]) / slope, 0)
        recent = [p[2] for p in use if p[2] and p[0] >= last * (1 - RECENT)]
        if recent:
            total = max(math.sqrt(total * statistics.median(recent)), last)
        return int(math.ceil(total)) if last >= FIRST_SHOWN * total else None


class WorkerBar:
    '''
    What dynesty gets in place of its tqdm bar in a worker process: the same few methods, and instead of drawing it writes the sampler's
    state to `path` at most every WRITE_EVERY seconds (whole files only: written beside it and moved over). The file goes when the
    batch ends. A write that fails is given up quietly: a fit never stops for its progress.
    '''

    def __init__(self, path, total=None, initial=0, **ignored):
        self.path, self.n, self.total, self.postfix = path, initial, total, ''
        self.trajectory, self.began, self.wrote = Trajectory(), time.time(), 0.0
        self.closed = False

    def set_postfix_str(self, s='', refresh=True):
        self.postfix = s

    def update(self, n=1):
        self.n += n
        self.trajectory.add(self.n, self.postfix, self.total)              # dynesty keeps its own estimate in `total`
        now = time.monotonic()
        if now - self.wrote >= WRITE_EVERY:
            self.wrote = now
            self.write()

    def write(self):
        try:
            beside = f'{self.path}.part'
            with open(beside, 'w') as f:
                json.dump({'n': self.n, 'total': self.trajectory.total(), 'began': self.began}, f)
            os.replace(beside, self.path)
        except (OSError, ValueError):
            pass

    def close(self):
        if not self.closed:
            self.closed = True
            forget(self.path)

    def set_description(self, *args, **kwargs):
        pass

    def refresh(self, *args, **kwargs):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def forget(path):
    '''Remove a state file and its half-written neighbour, if they are there.'''
    for name in (path, f'{path}.part'):
        try:
            os.remove(name)
        except OSError:
            pass


def state_files(folder):
    '''The paths of the state files in `folder` (an empty list if it cannot be read).'''
    try:
        return [os.path.join(folder, n) for n in os.listdir(folder) if n.startswith('progress_') and n.endswith('.json')]
    except OSError:
        return []


def read_states(folder, since=0.0):
    '''
    What the workers' samplers last wrote, a list of {'n', 'total' (or None), 'began'} for the batches being sampled. A file from before
    `since` (an earlier pool), and one that cannot be read or does not hold what it should, is left out.
    '''
    states = []
    for path in state_files(folder):
        try:
            if os.path.getmtime(path) < since:
                continue
            with open(path) as f:
                state = json.load(f)
            total = state['total']
            states.append({'n': int(state['n']), 'began': float(state['began']), 'total': None if total is None else int(total)})
        except (OSError, ValueError, TypeError, KeyError):
            continue
    return states


def fraction(state):
    '''How far a batch is, 0 to 0.99, or None if its sampler cannot say yet.'''
    return min(state['n'] / state['total'], 0.99) if state['total'] else None


def time_left(running, waiting, durations, processes, now):
    '''
    Seconds until every batch is done, or None if there is nothing to go on. `running` are the states of the batches being sampled,
    `waiting` how many have not started, `durations` the seconds each finished batch took. A batch being sampled ends when its own
    sampler expects to; one that has not started takes the mean of those finished and expected; each goes to the first process that is
    free (TransitFit hands them out in small groups, so the end can be a little later than this).
    '''
    elapsed = [max(now - s['began'], 0.0) for s in running]
    expected = [t / f if (f := fraction(s)) else None for s, t in zip(running, elapsed)]
    known = list(durations) + [e for e in expected if e]
    if not known:
        return None
    mean = sum(known) / len(known)
    free = [max((e or mean) - t, 0.0) for e, t in zip(expected, elapsed)]
    free += [0.0] * max(processes - len(free), 0)
    heapq.heapify(free)
    for _ in range(waiting):
        heapq.heappush(free, heapq.heappop(free) + mean)
    return max(free)


class Place:
    '''
    Where in the fit the parent process is, read from TransitFit's own lines ("Filter 1 of 2", "Running batch 2 of 5", "Running folded
    retrievals..."), and how long the batches of this group took.
    '''
    FILTER = re.compile(r'^Filter (\d+) of (\d+)$')
    BATCH = re.compile(r'^Running batch (\d+) of (\d+)$')

    def __init__(self):
        self.filter = self.batch = None
        self.folded, self.durations = False, []

    def line(self, line):
        line = line.strip()
        if m := self.FILTER.match(line):
            self.filter, self.batch, self.folded, self.durations = (int(m[1]), int(m[2])), None, False, []
        elif line.startswith('Running folded retrievals'):
            self.filter, self.batch, self.folded, self.durations = None, None, True, []
        elif m := self.BATCH.match(line):
            self.batch = (int(m[1]), int(m[2]))

    def short(self):
        '''For the status line: "Filter 1/2 batch 2/5", "Batch 2/5", "Folded fit", or "" when there is one batch and nothing to add.'''
        many_filters = self.filter is not None and self.filter[1] > 1
        parts = [f'Filter {self.filter[0]}/{self.filter[1]}'] if many_filters else (['Folded fit'] if self.folded else [])
        if self.batch is not None and self.batch[1] > 1:
            parts.append(f'{"batch" if parts else "Batch"} {self.batch[0]}/{self.batch[1]}')
        return ' '.join(parts)

    def finished(self, seconds):
        '''A batch took `seconds`. Returns (batches of this group still to do, about how many seconds they will take).'''
        self.durations.append(seconds)
        left = self.batch[1] - self.batch[0] if self.batch is not None else 0
        return left, left * sum(self.durations) / len(self.durations)
