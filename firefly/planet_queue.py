"""
Several planets, each with its own settings (ADR 0069).

Each planet is fitted by `firefly()` in a process of its own, so that one that crashes or is ended by the system does not take the others with it. What was done is kept in a file, so that a
queue that was stopped goes on where it was.
"""
import contextlib
import inspect
import io
import json
import os
import pickle
import signal
import subprocess
import sys
import threading
import time
import zipfile
from dataclasses import dataclass, field

import pandas as pd
from tabulate import tabulate

from . import archive
from .auto_retrieval import firefly
from .config import FitConfig
from .console import pinned, pinned_status, stage
from .console import say as say_line
from .console.messages import clock
from .console.sampling import HEARTBEAT
from .console.telling import STATUS, last_told
from .console.workers import defined_in_main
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
SHOWN = (('Rp/R*', 'rp/r*'), ('a/R*', 'a/r*'), ('inclination', 'inc'), ('b', 'b'))


class Queue:
    '''
    A list of planets to fit, each with its own settings.

        q = Queue()
        q.add('WASP-43 b')
        q.add('HD 3167 b', nlive=2000)
        q.run()

    `name` is the folder below firefly/queue/ that holds the logs and what was done: a queue made again with the same name, in the same working directory, goes on where the last one was, so
    that a script can simply be started again. Use another name for a queue that has nothing to do with the last.

    `share=True` lets planets overlap and share the cores: each batch asks for one of `cores` (default: as many as a fit takes by itself, see `nprocs` of `firefly()`) before it is sampled and gives it back after it,
    and the next planet begins when a core is left over. `share=False` fits them one after another, each with all cores.

    For a machine with more or less in it than usual: `cores` is the most batches that are sampled at once, over all planets, and can be more than the 8 that a fit takes by itself; `planets` (default 3) is how many may be open
    at once when they share. Each open planet holds its light curves and samples in memory, so give fewer planets, or fewer cores, if the memory runs out.
    '''

    def __init__(self, name='queue', share=False, cores=None, planets=MOST_OPEN):
        if not name or name in ('.', '..') or any(c in str(name) for c in '/\\:'):
            raise ValueError(f'{name!r} cannot be the name of a queue: it is used as the name of a folder.')
        if share and fcntl is None:
            raise ValueError('share=True needs a system with flock (macOS, Linux).')
        for word, number in (('cores', default_processes() if cores is None else cores), ('planets', planets)):
            if isinstance(number, bool) or not isinstance(number, int) or number < 1:
                raise ValueError(f'{word} must be a whole number from 1, not {number!r}.')
        self.name, self.share, self.cores, self.planets = str(name), bool(share), default_processes() if cores is None else cores, planets
        self.in_use = 0                         # cores that sample now, for the status line
        self.jobs = []
        self.folder = os.path.join('firefly', 'queue', self.name)

    def __len__(self):
        return len(self.jobs)

    def add(self, planet, **settings):
        '''
        Add `planet` with the arguments of `firefly()` as its `settings`. The settings are checked now. The same planet can be added more than once, with the same settings or others. Returns
        the queue.

        Raises TypeError for a name that is not an argument of `firefly()`, and ValueError for a value it does not take, for `edit_priors=True` (nobody is there to edit them) and for a detrending model
        that is defined in the script itself, which the planet's own process could not import: put it in a module.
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
        Fit the planets that have no result yet and print a table at the end. A planet that fails, or whose process is ended, does not stop the others; it is tried again the next time
        `run()` is called. Ctrl-C ends the planets that are running and then the queue. Returns the table, a DataFrame with a row for each planet: planet, state ('done', 'failed'), verdict, the medians and errors of
        Rp/R*, a/R*, the inclination and b, minutes, zip, log and error.
        '''
        if not self.jobs:
            say('The queue is empty: add planets with add().')
            return self.table([])
        os.makedirs(self.folder, exist_ok=True)
        entries = self.match(self.load())
        waiting = [e for e in entries if e['state'] != 'done']
        with pinned_status(), ended_by_signals():
            stage('Queue')
            before = f' {plural(len(entries) - len(waiting), "planet")} done before.' if len(waiting) < len(entries) else ''
            how = f'up to {self.planets} at a time, sharing {plural(self.cores, "core")}' if self.share else 'one after another'
            say(f'{plural(len(waiting), "planet")} to fit, {how}.{before} Logs in {self.folder}.')
            running, began = [], time.monotonic()
            try:
                with pinned.task(lambda: self.lines(entries, running, began)):
                    self.fit_all(waiting, entries, running)
            finally:
                for r in running:
                    r.entry['state'] = 'stopped'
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
        width = max((len(r.entry['asked']) for r in planets), default=0) + 1
        return [' · '.join(first)] + [r.text(width) for r in planets]

    def fit_all(self, waiting, entries, running):
        '''Fit the planets of `waiting`, keeping those that are open in the list `running`. One at a time, or as many as `room` allows if the cores are shared.'''
        slots = Slots(os.path.join(self.folder, 'cores'), self.cores) if self.share else None
        if slots:
            slots.clear()
            names = {e['number']: resolved(e['asked']) for e in waiting}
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

    def load(self):
        '''The entries of the last run of this queue, [] if there are none or the file cannot be read.'''
        try:
            with open(self.record, encoding='utf-8') as f:
                return json.load(f)
        except FileNotFoundError:
            return []
        except (OSError, ValueError) as e:
            say(f'What this queue did before could not be read ({type(e).__name__}: {e}), so it starts from the beginning.')
            return []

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
            words = {name: repr(settings[name]) for name in sorted(settings)}
            found = next((e for e in done if e['asked'] == planet and e['settings'] == words), None)
            if found:
                done.remove(found)
            entries.append({**(found or dict(asked=planet, settings=words, state='waiting')), 'number': n})
        return entries

    # --- one planet --------------------------------------------------------------------------------------------------------------------

    def start(self, entry, entries, slots=None):
        '''Start the process of one planet and return it as a Running.'''
        n, place = entry['number'], f"{entry['number']} of {len(entries)}: {entry['asked']}"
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
            row = dict(planet=e.get('planet') or e['asked'], state=e['state'], verdict=e.get('verdict'))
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
        return f"{self.entry['asked'] + ':':<{width}} {last_told(self.status) or 'Starting'}"


def resolved(planet):
    '''The archive's name of the planet the user meant, so that two ways to write one planet are seen as one; the plain name if the archive cannot be read.'''
    try:
        if archive.catalog.nasa is None:
            archive.catalog.load()
        return archive.catalog.search(planet)[0][0]
    except Exception:
        return ''.join(planet.lower().split())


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
    '''End the processes of planets and every process they started: asked first, as Ctrl-C would, and killed after PATIENCE seconds.'''
    for sent, wait in ((signal.SIGINT, PATIENCE), (signal.SIGKILL, 5)):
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
        say(f"The values of {said['planet']} could not be read from its zip ({type(e).__name__}: {e}).")
    return dict(said, state='done')


def read_values(path):
    '''{name: (median, lower, upper)} of SHOWN from the posterior.csv in the zip `path`; Rp/R* is that of the first filter.'''
    with zipfile.ZipFile(path) as z:
        member = next((n for n in z.namelist() if n.endswith('output_parameters/posterior.csv')), None)
        if member is None:
            raise FileNotFoundError('it has no posterior.csv')
        table = pd.read_csv(io.BytesIO(z.read(member))).drop_duplicates('Parameter').set_index('Parameter')
    return {name: tuple(float(table.loc[key, c]) for c in ('Median', 'Lower_error', 'Upper_error')) for name, key in SHOWN if key in table.index}
