"""
Several planets, each with its own settings (ADR 0069).

Each planet is fitted by `firefly()` in a process of its own, so that one that crashes or is ended by the system does not take the others with it. What was done is kept in a file, so that a
queue that was stopped goes on where it was.
"""
import contextlib
import glob
import inspect
import io
import json
import os
import pickle
import re
import signal
import subprocess
import sys
import threading
import time
import zipfile
from dataclasses import dataclass, field

import pandas as pd
from tabulate import tabulate

from .prior import archive
from .auto_retrieval import firefly
from .config import FitConfig
from .console import pinned, pinned_status, stage
from .console import say as say_line
from .console import waiting as spinner
from .console.messages import clock
from .console.sampling import HEARTBEAT
from .console.telling import STATUS, last_told
from .console.workers import defined_in_main
from .retrieval.output import timestamp
from .runner import OUTCOME
from .utils.processes import default_processes
from .utils.slots import Slots, fcntl
from .utils.text import plural

SETTINGS = [name for name in inspect.signature(firefly).parameters if name != 'targets']
# What a planet's process runs: the package this one uses, first on the path, and nothing else from the folder it is started in
START = 'import pickle, sys; sys.path.insert(0, sys.argv[1]); from firefly import firefly; planet, settings = pickle.load(open(sys.argv[2], "rb")); firefly(planet, **settings)'
PACKAGE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MOST_OPEN = 3           # planets at once, unless the queue is told otherwise: each holds its curves and samples in memory
SETTLED = 15.           # seconds that a core has to stay free before the next planet is opened: the workers of a planet do not all ask at the same moment
LOOK = 0.5              # seconds between two looks at the planets that are running
PATIENCE = 20           # seconds that a planet gets to end by itself after Ctrl-C
HOME = os.path.join('firefly_runs', 'queue')         # below the working directory: a folder for each queue
UNNAMED = re.compile(r' \d\d-\S+-\d{4} \d\d:\d\d:\d\d$')         # how the folder of a queue without a name ends: timestamp()
SHOWN = ('Rp/R*', 'rp/r*'), ('a/R*', 'a/r*'), ('inclination', 'inc'), ('b', 'b')


class Queue:
    '''
    Fit a list of planets, each with its own settings.

        >>> from firefly import Queue
        >>> q = Queue()
        >>> q.add('WASP-43 b')
        >>> q.add('HD 3167 b', nlive=2000)
        >>> q.run()

    The progress is saved as the queue runs, so if it is interrupted, running the same
    script again will continue from where it stopped.

    Parameters
    ----------
    name : str, optional
        The name of the folder in firefly_runs/queue/ used to save the progress. The default
        is None, which creates a new folder for each different list of planets. If a name
        is given, the same folder is always used.
    share : bool, optional
        If True, planets are fitted alongside each other, and share the available cores.
        If False, they are fitted one at a time. The default is None, which shares the cores
        on macOS and Linux. Sharing is not available on Windows.
    cores : int, optional
        The maximum number of batches to fit at once, across all planets. The default is
        None, which uses two fewer cores than are available, up to 8. A larger number can
        be given.
    planets : int
        The maximum number of planets to fit at once, if share is True. Each holds its
        lightcurves and samples in memory, so reduce this if memory runs out. The default
        is 3.
    '''

    def __init__(self, name=None, share=None, cores=None, planets=MOST_OPEN):
        if name is not None and (not name or name in ('.', '..') or any(c in str(name) for c in '/\\:')):
            raise ValueError(f'{name!r} cannot be the name of a queue: it is used as the name of a folder.')
        if share and fcntl is None:
            raise ValueError('share=True needs a system with flock (macOS, Linux).')
        share = fcntl is not None if share is None else share
        for word, number in (('cores', default_processes() if cores is None else cores), ('planets', planets)):
            if isinstance(number, bool) or not isinstance(number, int) or number < 1:
                raise ValueError(f'{word} must be a whole number from 1, not {number!r}.')
        self.share, self.cores, self.planets = bool(share), default_processes() if cores is None else cores, planets
        self.in_use = 0                         # cores that sample now, for the status line
        self.jobs = []
        self.folder = os.path.join(HOME, str(name)) if name is not None else None           # without a name it is chosen when the queue runs

    def __len__(self):
        return len(self.jobs)

    def add(self, planet, **settings):
        '''
        Add a planet to the queue.

        The settings are checked immediately, rather than when the planet is fitted. The same
        planet can be added more than once, for example with different settings.

        Parameters
        ----------
        planet : str
            The name of the planet.
        **settings
            Any of the arguments of firefly().

        Returns
        -------
        Queue
            The queue itself.

        Raises
        ------
        TypeError
            If a setting is not an argument of firefly().
        ValueError
            If the value of a setting is not valid, if edit_priors is True, or if the script
            defines its own detrending function. The latter should be placed in a separate
            module and imported.
        '''
        if not isinstance(planet, str) or not planet.strip():
            raise ValueError(f'A planet is added by its name, not {planet!r}.')
        unknown = [name for name in settings if name not in SETTINGS]
        if unknown:
            raise TypeError(f"firefly() has no argument {', '.join(map(repr, unknown))}.")
        if settings.get('edit_priors'):
            raise ValueError('edit_priors=True waits for you to edit the priors, which a queue cannot do.')
        if not 0 < settings.get('curve_sample', 1) <= 1:
            raise ValueError('curve_sample must be in the range 0 < curve_sample <= 1.')
        if defined_in_main(settings.get('detrending_list')):
            raise ValueError('The detrending model is defined in this script, which the process of the planet cannot import. Put it in a module and import it from there.')
        FitConfig(**settings).resolve()
        pickle.dumps(settings)                  # what cannot be handed to another process is refused here and not at night
        self.jobs.append((planet.strip(), dict(settings)))
        return self

    def run(self):
        '''
        Fit each planet which does not yet have a result, and print a table once complete.

        If a fit fails, the queue continues with the next planet, and the fit is repeated the
        next time the queue is run. To stop the queue, press Ctrl-C.

        Returns
        -------
        pandas.DataFrame
            A row for each planet, containing its state ('done' or 'failed'), the verdict, the
            median and errors of Rp/R*, a/R*, the inclination and b, the time taken in minutes,
            the location of the zip and log files, and any error.
        '''
        if not self.jobs:
            say('The queue is empty. Add planets with add().')
            return self.table([])
        with pinned_status(), ended_by_signals():
            stage('Queue')
            with spinner('Reading the exoplanet archives'):
                names = [resolved(planet) for planet, _ in self.jobs]
            folder, before = (self.folder, None) if self.folder else self.earlier()
            self.folder = folder or new_folder(names)
            os.makedirs(self.folder, exist_ok=True)
            entries = self.match(self.load() if before is None else before)
            for e, name in zip(entries, names):
                e['name'] = name
            waiting = [e for e in entries if e['state'] != 'done']
            before = f' {plural(len(entries) - len(waiting), "planet")} done before.' if len(waiting) < len(entries) else ''
            how = f'up to {self.planets} at a time, sharing {plural(self.cores, "core")}' if self.share and len(waiting) > 1 else 'one after another'
            say(f'{plural(len(waiting), "planet")} to fit, {how}.{before} Logs in {self.folder}.')
            running, began = [], time.monotonic()
            try:
                with pinned.task(lambda: self.lines(entries, running, began)):
                    self.fit_all(waiting, entries, running)
            finally:
                for r in running:
                    r.entry['state'] = 'stopped'
                if running:
                    say(f'Ending {plural(len(running), "planet")}, which can take up to {PATIENCE} s. Press Ctrl-C again to end {"it" if len(running) == 1 else "them"} immediately.')
                end([r.process for r in running])
                self.save(entries)
                table = self.table(entries)
                self.show(table)
        return table

    def lines(self, entries, running, began):
        '''What is pinned to the bottom of the terminal: a line for the queue and one for each planet that is open.'''
        states = [e['state'] for e in entries]
        failed = states.count('failed')
        first = [f"Queue: {states.count('done')} of {len(entries)} done" + (f', {failed} failed' if failed else ''), f"{states.count('waiting')} waiting", clock(time.monotonic() - began)]
        if self.share:
            first.insert(2, f'{self.in_use} of {self.cores} cores')
        planets = list(running)
        width = max((len(called(r.entry)) for r in planets), default=0) + 1
        return [' · '.join(first)] + [r.text(width) for r in planets]

    def fit_all(self, waiting, entries, running):
        '''Fit the planets of `waiting`, keeping those that are open in the list `running`. One at a time, or as many as `room` allows if the cores are shared.'''
        slots = Slots(os.path.join(self.folder, 'cores'), self.cores) if self.share else None
        if slots:
            slots.clear()
            names = {e['number']: ''.join(called(e).lower().split()) for e in waiting}
        waiting, since = list(waiting), None
        spoke = began = time.monotonic()
        while waiting or running:
            if slots:
                self.in_use = self.cores - slots.free()
            if not pinned.running and time.monotonic() - spoke >= HEARTBEAT:          # a log: say now and then how far everything is
                spoke = time.monotonic()
                for line in self.lines(entries, running, began):
                    say(line.replace(' · ', ', ') + '.')
            for r in [r for r in running if r.process.poll() is not None]:
                running.remove(r)
                self.finish(r, entries)
            if not (waiting and self.room(slots, running)):
                since = None
            elif since is None:
                since = time.monotonic()            # there is room from now on
            if since is not None and (not running or time.monotonic() - since >= SETTLED):
                open_now = {names[r.entry['number']] for r in running} if slots else ()
                ready = next((e for e in waiting if not slots or names[e['number']] not in open_now), None)       # two fits of one planet would write in one folder
                if ready:
                    waiting.remove(ready)
                    running.append(self.start(ready, entries, slots))
                    since = None
            time.sleep(LOOK)

    def room(self, slots, running):
        '''Whether another planet can be opened: none is open; or the cores are shared, fewer than `planets` are, all have begun to sample (one at a time downloads), and a core is free that none of them waits for.'''
        if not running:
            return True
        return slots is not None and len(running) < self.planets and all(slots.begun(r.entry['number']) for r in running) and not slots.asking() and slots.free() > 0

    # --- what was done -----------------------------------------------------------------------------------------------------------------

    @property
    def record(self):
        '''The file that says what was done.'''
        return os.path.join(self.folder, 'queue.json')

    def load(self, record=None):
        '''The entries of the last run of this queue (or those in the file `record`), [] if there are none or the file cannot be read.'''
        try:
            with open(record or self.record, encoding='utf-8') as f:
                return json.load(f)
        except FileNotFoundError:
            return []
        except (OSError, ValueError) as e:
            say(f'Unable to read the progress of this queue ({type(e).__name__}: {e}), so it will start from the beginning.')
            return []

    def earlier(self):
        '''
        The folder and the entries of an earlier queue without a name that this one goes on from, (None, []) if there is none. One with the same planets and settings gives both, the newest first. One whose
        planets are all in this queue, which has more, gives its entries alone, the one with the most planets first: its folder stays as it is.
        '''
        jobs, found = [(planet, in_words(settings)) for planet, settings in self.jobs], []
        for record in glob.glob(os.path.join(HOME, '*', 'queue.json')):
            before, left = self.load(record) if UNNAMED.search(os.path.dirname(record)) else [], list(jobs)
            try:
                for e in before:
                    left.remove((e['asked'], e['settings']))
            except ValueError:              # one that is not in this queue
                continue
            if before:
                found.append((len(before), os.path.getmtime(record), os.path.dirname(record), before))
        if not found:
            return None, []
        n, _, folder, before = max(found, key=lambda f: f[:2])
        if n == len(jobs):
            say('Continuing the earlier queue of these planets. To fit them again, give the queue a name.')
            return folder, before
        done = sum(e['state'] == 'done' for e in before)
        if done:
            say(f'{plural(done, "result")} carried over from {folder}. To fit {"it" if done == 1 else "them"} again, give the queue a name.')
        return None, before

    def save(self, entries):
        '''Write `entries`, whole or not at all: a queue can be cut off at any moment.'''
        with open(f'{self.record}.tmp', 'w', encoding='utf-8') as f:
            json.dump(entries, f, indent=2)
        os.replace(f'{self.record}.tmp', self.record)

    def match(self, before):
        '''
        An entry for each job, with its result from `before` (the last run's entries) where the planet and all settings are the same and its zip is still there. Of jobs that are the same the first gets the
        first result.
        '''
        done = [e for e in before if e.get('state') == 'done' and os.path.exists(e.get('zip') or '')]
        entries = []
        for n, (planet, settings) in enumerate(self.jobs, 1):
            words = in_words(settings)
            found = next((e for e in done if e['asked'] == planet and e['settings'] == words), None)
            if found:
                done.remove(found)
            entries.append({**(found or dict(asked=planet, settings=words, state='waiting')), 'number': n})
        return entries

    # --- one planet --------------------------------------------------------------------------------------------------------------------

    def start(self, entry, entries, slots=None):
        '''Start the process of one planet and return it as a Running.'''
        n, place = entry['number'], f"{entry['number']} of {len(entries)}: {called(entry)}"
        job, told, status, log = (os.path.join(self.folder, f"{n} {entry['asked'].replace(os.sep, '_')}{end}") for end in ('.pkl', '.json', '.status', '.log'))
        planet, settings = self.jobs[n - 1]
        with open(job, 'wb') as f:
            pickle.dump((planet, {'nprocs': self.cores, **settings}), f)
        for path in (told, status):
            if os.path.exists(path):
                os.remove(path)
        entry.update(state='running', log=os.path.abspath(log))
        self.save(entries)
        say(place + (f" ({', '.join(f'{k}={v}' for k, v in entry['settings'].items())})" if entry['settings'] else ''))
        environment = {**os.environ, OUTCOME: os.path.abspath(told), STATUS: os.path.abspath(status), 'PYTHONUNBUFFERED': '1', **(Slots(slots.folder, slots.cores, n).environment() if slots else {})}
        with open(log, 'w', encoding='utf-8') as out:
            process = subprocess.Popen([sys.executable, '-c', START, PACKAGE, job], stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT, env=environment, start_new_session=True)
        return Running(entry, place, process, job, told, status, log)

    def finish(self, r, entries):
        '''Write what came of a planet whose process has ended, `r`, into its entry, and say it.'''
        entry, minutes = r.entry, (time.monotonic() - r.began) / 60
        entry.update(outcome(r.told, r.process.returncode, r.log), minutes=round(minutes, 1))
        for path in (r.job, r.told, r.status):
            if os.path.exists(path):
                os.remove(path)
        self.save(entries)
        how = f"done in {minutes:.0f} min: {entry['verdict'] or 'no verdict'}" + (' (a repaired fit)' if entry.get('repaired') else '') if entry['state'] == 'done' else f"failed after {minutes:.0f} min: {entry['error']}"
        say(f'{r.place} {how}.')

    # --- the table ---------------------------------------------------------------------------------------------------------------------

    def table(self, entries):
        '''The entries as a DataFrame, one row for each planet.'''
        rows = []
        for e in entries:
            row = dict(planet=e.get('planet') or called(e), state=e['state'], verdict=e.get('verdict'))
            for name, _ in SHOWN:
                row[name], row[f'{name} lower'], row[f'{name} upper'] = (e.get('values') or {}).get(name, (None,) * 3)
            rows.append({**row, 'minutes': e.get('minutes'), 'zip': e.get('zip'), 'log': e.get('log'), 'error': e.get('error')})
        return pd.DataFrame(rows, columns=['planet', 'state', 'verdict'] + [f'{name}{side}' for name, _ in SHOWN for side in ('', ' lower', ' upper')] + ['minutes', 'zip', 'log', 'error'])

    def show(self, table):
        '''Print the table, and write all of it to summary.csv in the queue's folder.'''
        path = os.path.join(self.folder, 'summary.csv')
        table.to_csv(path, index=False)
        from .console.results_block import value
        shown = [[r['planet'], r['state'] if pd.isna(r['verdict']) else r['verdict'], *('' if pd.isna(r[name]) else value(r[name], (r[f'{name} lower'], r[f'{name} upper'])) for name in ('Rp/R*', 'a/R*', 'b')), '' if pd.isna(r['minutes']) else f"{r['minutes']:.0f}"]
                 for r in table.to_dict('records')]
        say(tabulate(shown, headers=['Planet', 'Verdict', 'Rp/R*', 'a/R*', 'b', 'Minutes'], tablefmt='psql', disable_numparse=True))
        say(f'All values, zips and logs are in {path}.')


@contextlib.contextmanager
def ended_by_signals():
    '''
    For the length of the block a request to end (SIGTERM) and the closing of the terminal (SIGHUP) raise SystemExit, so that the running planet is ended with the queue, as after Ctrl-C. Without this it
    would go on alone. Only in the main thread, where Python lets signals be handled.
    '''
    def stop(number, _):
        raise SystemExit(f'The queue was ended by {signal.Signals(number).name}.')
    before = {}
    if threading.current_thread() is threading.main_thread():
        for name in ('SIGTERM', 'SIGHUP'):
            if hasattr(signal, name) and signal.getsignal(getattr(signal, name)) != signal.SIG_IGN:        # nohup asks for the terminal's closing to be ignored
                before[getattr(signal, name)] = signal.signal(getattr(signal, name), stop)
    try:
        yield
    finally:
        for number, handler in before.items():
            signal.signal(number, handler)


def in_words(settings):
    '''The settings of a planet as they are written into the record and compared with it.'''
    return {name: repr(settings[name]) for name in sorted(settings)}


def new_folder(names):
    '''Make the folder of a queue without a name, called after its planets, the list `names`, and the time, and return it.'''
    more = f' and {len(names) - 1} more' if len(names) > 1 else ''
    while True:
        folder = os.path.join(HOME, f"{names[0].replace(os.sep, '_')}{more} {timestamp()}")
        try:
            os.makedirs(folder)
            return folder
        except FileExistsError:         # another queue of the same second
            time.sleep(0.2)


def say(text):
    '''Print a line at once: a queue is left alone for hours, and its output is often a file.'''
    say_line(text)
    sys.stdout.flush()


@dataclass
class Running:
    '''A planet whose process is running: its entry, how the queue calls it, the process and its files.'''
    entry: dict
    place: str
    process: subprocess.Popen
    job: str
    told: str
    status: str
    log: str
    began: float = field(default_factory=time.monotonic)

    def text(self, width=0):
        '''Its pinned line: its name, filled up to `width`, and what its own line would say if it had the terminal.'''
        return f"{called(self.entry) + ':':<{width}} {last_told(self.status) or 'Starting'}"


def resolved(planet):
    '''The archive's name of the planet the user meant, 'WASP-43 b' for 'wasp43b'; what the user wrote if the archive cannot be read or does not know it.'''
    try:
        if archive.catalog.nasa is None:
            archive.catalog.load()
        return archive.catalog.search(planet)[0][0]
    except Exception:
        return planet


def called(entry):
    '''How the queue calls the planet of `entry`: by its name in the archive once that is looked up, before it as the user wrote it.'''
    return entry.get('name') or entry['asked']


def last_line(log):
    '''The last line with something on it in the file `log`, shortened for the status line; '' if there is none yet.'''
    try:
        with open(log, 'rb') as f:
            f.seek(max(os.path.getsize(log) - 4096, 0))
            lines = [line.strip() for line in f.read().decode('utf-8', 'replace').splitlines() if line.strip()]
        return lines[-1][:90] if lines else ''
    except OSError:
        return ''


def end(processes):
    '''
    End the processes of planets and every process they started: asked first, as Ctrl-C would, and killed after PATIENCE seconds, or at once if the user presses Ctrl-C again. None is left: one that lives on would
    remove its planet's folder when it ends, and that can be the folder of the next queue.
    '''
    for sent, wait in ((signal.SIGINT, PATIENCE), (signal.SIGKILL, 5)):
        with contextlib.suppress(KeyboardInterrupt, SystemExit):            # the user's second Ctrl-C, or a closed terminal: go on to the kill
            for process in processes:
                with contextlib.suppress(ProcessLookupError, PermissionError):
                    os.killpg(process.pid, sent)            # also when the planet has ended: it can have left a worker behind
            until = time.monotonic() + wait
            for process in processes:
                with contextlib.suppress(subprocess.TimeoutExpired):
                    process.wait(max(until - time.monotonic(), 0.1))


def outcome(told, code, log):
    '''What came of a planet: a dict with `state` and, from the file `told` that the run wrote and its zip, planet, zip, verdict, reasons, repaired and values, or an `error`. `code` is the exit code of the process.'''
    try:
        with open(told, encoding='utf-8') as f:
            said = json.load(f)
    except (OSError, ValueError):
        how = f'its process was ended by {signal.Signals(-code).name}' if code < 0 else f'its process ended with code {code} and no result'
        line = last_line(log)
        return dict(state='failed', error=how + (f' ("{line}")' if line else ''))
    if said.get('error'):
        return dict(said, state='failed')
    try:
        said['values'] = read_values(said['zip'])
    except Exception as e:                      # the fit is there: the table is only the poorer for it
        say(f"Unable to read the values of {said['planet']} from its zip file ({type(e).__name__}: {e}).")
    return dict(said, state='done')


def read_values(path):
    '''{name: (median, lower, upper)} of SHOWN from the posterior.csv in the zip `path`; Rp/R* is that of the first filter.'''
    with zipfile.ZipFile(path) as z:
        member = next((n for n in z.namelist() if n.endswith('output_parameters/posterior.csv')), None)
        if member is None:
            raise FileNotFoundError('it has no posterior.csv')
        table = pd.read_csv(io.BytesIO(z.read(member))).drop_duplicates('Parameter').set_index('Parameter')
    return {name: tuple(float(table.loc[key, c]) for c in ('Median', 'Lower_error', 'Upper_error')) for name, key in SHOWN if key in table.index}
