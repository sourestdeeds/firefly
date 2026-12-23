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

import pandas as pd
from tabulate import tabulate

from .auto_retrieval import firefly
from .config import FitConfig
from .console import pinned, pinned_status, stage
from .console import say as say_line
from .console.messages import clock
from .console.workers import defined_in_main
from .runner import OUTCOME
from .utils.text import plural

SETTINGS = [name for name in inspect.signature(firefly).parameters if name != 'targets']
# What a planet's process runs: the package this one uses, first on the path, and nothing else from the folder it is started in
START = 'import pickle, sys; sys.path.insert(0, sys.argv[1]); from firefly import firefly; planet, settings = pickle.load(open(sys.argv[2], "rb")); firefly(planet, **settings)'
PACKAGE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
    '''

    def __init__(self, name='queue'):
        if not name or name in ('.', '..') or any(c in str(name) for c in '/\\:'):
            raise ValueError(f'{name!r} cannot be the name of a queue: it is used as the name of a folder.')
        self.name = str(name)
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
        Fit the planets that have no result yet, one after another, and print a table at the end. A planet that fails, or whose process is ended, does not stop the others; it is tried again the next time
        `run()` is called. Ctrl-C ends the planet that is running and then the queue. Returns the table, a DataFrame with a row for each planet: planet, state ('done', 'failed'), verdict, the medians and errors of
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
            say(f'{plural(len(waiting), "planet")} to fit, one after another.{before} Logs in {self.folder}.')
            try:
                for entry in waiting:
                    self.fit(entry, entries)
            finally:
                self.save(entries)
                table = self.table(entries)
                self.show(table)
        return table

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

    def fit(self, entry, entries):
        '''Fit one planet in a process of its own and write what came of it into its `entry`.'''
        n, place = entry['number'], f"{entry['number']} of {len(entries)}: {entry['asked']}"
        job, told, log = (os.path.join(self.folder, f"{n} {entry['asked'].replace(os.sep, '_')}{end}") for end in ('.pkl', '.json', '.log'))
        with open(job, 'wb') as f:
            pickle.dump(self.jobs[n - 1], f)
        if os.path.exists(told):
            os.remove(told)
        entry.update(state='running', log=os.path.abspath(log))
        self.save(entries)
        say(place + (f" ({', '.join(f'{k}={v}' for k, v in entry['settings'].items())})" if entry['settings'] else ''))
        began = time.monotonic()
        with open(log, 'w', encoding='utf-8') as out, pinned.task(lambda: f'{place}, {clock(time.monotonic() - began)}: {last_line(log)}'):
            process = subprocess.Popen([sys.executable, '-c', START, PACKAGE, job], stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT, env={**os.environ, OUTCOME: os.path.abspath(told), 'PYTHONUNBUFFERED': '1'}, start_new_session=True)
            try:
                code = process.wait()
            except BaseException:               # Ctrl-C, or anything else that ends the queue: the planet does not go on alone
                entry.update(state='stopped')
                end(process)
                raise
        entry['minutes'] = round((time.monotonic() - began) / 60, 1)
        entry.update(outcome(told, code, log))
        os.remove(job)
        if os.path.exists(told):
            os.remove(told)
        self.save(entries)
        how = f"done in {entry['minutes']:.0f} min: {entry['verdict'] or 'no verdict'}" + (' (a repaired fit)' if entry.get('repaired') else '') if entry['state'] == 'done' else f"failed after {entry['minutes']:.0f} min: {entry['error']}"
        say(f'{place} {how}.')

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


def last_line(log):
    '''The last line with something on it in the file `log`, shortened for the status line; '' if there is none yet.'''
    try:
        with open(log, 'rb') as f:
            f.seek(max(os.path.getsize(log) - 4096, 0))
            lines = [line.strip() for line in f.read().decode('utf-8', 'replace').splitlines() if line.strip()]
        return lines[-1][:90] if lines else ''
    except OSError:
        return ''


def end(process):
    '''End a planet's process and every process it started: asked first, as Ctrl-C would, and killed after PATIENCE seconds.'''
    for sent, wait in ((signal.SIGINT, PATIENCE), (signal.SIGKILL, 5)):
        try:
            os.killpg(process.pid, sent)
        except (ProcessLookupError, PermissionError):
            pass
        try:
            process.wait(wait)              # and on: the planet can have ended and left a worker behind
        except subprocess.TimeoutExpired:
            pass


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
        member = next(n for n in z.namelist() if n.endswith('output_parameters/posterior.csv'))
        table = pd.read_csv(io.BytesIO(z.read(member))).drop_duplicates('Parameter').set_index('Parameter')
    return {name: tuple(float(table.loc[key, c]) for c in ('Median', 'Lower_error', 'Upper_error')) for name, key in SHOWN if key in table.index}
