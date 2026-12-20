"""
How a run looks in a terminal: a rule between the stages, a flickering firefly while Firefly waits for
a server, and the harmless warnings of other libraries left out.

Rules and the spinner are drawn only on a terminal. In a log file, a pipe or under test nothing is added,
so what programs read is unchanged. NO_COLOR and FIREFLY_PLAIN=1 turn them off too.
"""
import contextlib
import functools
import io
import os
import re
import sys
import threading
import time
import warnings

from rich import get_console
from rich.console import Console
from rich.spinner import SPINNERS

from . import flicker as _flicker
from .styling import ROLES as ROLE_STYLES, RoleProxy
from .workers import WorkerWatch, quiet_pools

# a firefly that drifts and flickers: a dim dot, then the bright and the faint star
SPINNERS['firefly'] = dict(interval=170, frames=[
    '·    ', ' ✦   ', '  ✧  ', '   ✦ ', '    ·', '   ✧ ', '  ✦  ', ' ✧   '])
GLOW = 'yellow'
PULSE = 0.05            # seconds between two redraws of the pinned line (20 a second, so that a flash of 0.1 s has two steps)

# the console that rich.print uses, so that a spinner and the prints made while it runs share one display
console = get_console()
_waiting = []          # the spinners drawn now: a second one inside the first would be two live displays


def active():
    '''True if rules and the spinner are drawn: a terminal, and neither NO_COLOR nor FIREFLY_PLAIN set.'''
    return console.is_terminal and not (os.environ.get('NO_COLOR') or os.environ.get('FIREFLY_PLAIN'))


class PinnedStatus:
    '''
    One firefly status line pinned to the bottom of the terminal for a whole run (ADR 0019), with everything else the run
    prints scrolling above it, as rich's Live display does when it redirects stdout and stderr. The tasks that used to draw
    their own spinner (`waiting`, `progress`, LDTk, the sampler bar) put their text on this line's stack instead, so that
    there is never a second live display. Only on a terminal; when it is not running, every one of them behaves as before.

    The line is redrawn by a thread of its own, which holds `gate` while it draws; a fork takes the gate first, so that no
    forked worker inherits a console or a stream that the thread was in the middle of writing (that hung a forked fit).
    While worker processes run, `hide()` blanks the line so their output lands on a clean line.
    '''

    def __init__(self):
        self.live, self.stack, self.stage_title = None, [], ''
        self.pid, self.streams, self.hidden = None, None, False
        self.gate, self.stopping, self.thread = threading.Lock(), threading.Event(), None
        self.flicker, self.began = _flicker.Flicker(), time.monotonic()      # the firefly of the line (ADR 0038) and when it started

    @property
    def running(self):
        return self.live is not None

    def start(self):
        if self.live is not None or not active() or _waiting:
            return False
        from rich.live import Live
        self.pid, self.streams, self.hidden = os.getpid(), (sys.stdout, sys.stderr), False
        self.flicker, self.began = _flicker.Flicker(), time.monotonic()
        # our own stand-ins for stdout and stderr, not rich's: they colour each line and do not read [brackets] as markup
        self.live = Live(_PinnedLine(self), console=console, transient=True, auto_refresh=False,
                         redirect_stdout=False, redirect_stderr=False)
        self.live.start(refresh=True)
        sys.stdout, sys.stderr = RoleProxy(console, sys.stdout), RoleProxy(console, sys.stderr)
        self.stopping.clear()
        self.thread = threading.Thread(target=self._pulse, daemon=True)
        self.thread.start()
        return True

    def _pulse(self):
        while not self.stopping.wait(PULSE):
            with self.gate:
                live = self.live
                if live is not None and not self.stopping.is_set():
                    live.refresh()

    def stop(self):
        self.stopping.set()
        thread, self.thread = self.thread, None
        if thread is not None and thread is not threading.current_thread():
            thread.join(2)
        live, self.live = self.live, None
        if live is not None:
            for name in ('stdout', 'stderr'):        # an unfinished line is printed, then the real streams are put back
                stand_in = getattr(sys, name)
                if isinstance(stand_in, RoleProxy):
                    stand_in.flush()
                    setattr(sys, name, stand_in.stream)
            live.stop()                  # clears the line

    def hide(self):
        '''Blank the line (worker processes are about to print): the cursor is then at the start of an empty line.'''
        if self.live is not None and not self.hidden:
            self.hidden = True
            with self.gate:
                self.live.refresh()

    def show(self):
        self.hidden = False

    def before_fork(self):
        self.gate.acquire()

    def after_fork_parent(self):
        self.gate.release()

    def after_fork_child(self):
        self.gate.release()
        self.forked()

    def forked(self):
        '''In a forked worker: the display is not this process's, print to the real streams and draw nothing.'''
        if self.live is not None and self.pid != os.getpid():
            sys.stdout, sys.stderr = self.streams
            self.live, self.stack, self.thread = None, [], None

    def text(self):
        top = self.stack[-1][0] if self.stack else (self.stage_title or 'Working')
        return top() if callable(top) else top

    @contextlib.contextmanager
    def task(self, text=''):
        '''A task on the line while the block runs; the block gets its entry, a list whose first item is the text.'''
        entry = [text]
        self.stack.append(entry)
        try:
            yield entry
        finally:
            if entry in self.stack:
                self.stack.remove(entry)


pinned = PinnedStatus()
if hasattr(os, 'register_at_fork'):
    # `pinned` is looked up when the hook runs, so a test that replaces it is still covered
    os.register_at_fork(before=lambda: pinned.before_fork(), after_in_parent=lambda: pinned.after_fork_parent(),
                        after_in_child=lambda: pinned.after_fork_child())


def light_background():
    '''
    True if the terminal has a light background: FIREFLY_THEME=light or dark says so, else the COLORFGBG hint some terminals set
    ("15;0" is white on black, "0;15" black on white; its last number is the background, 7 and 15 being light). With neither, dark: there
    is no reliable way to ask a terminal (an OSC query hangs on some), and macOS Terminal does not set COLORFGBG.
    '''
    theme = os.environ.get('FIREFLY_THEME', '').strip().lower()
    if theme in ('light', 'dark'):
        return theme == 'light'
    background = os.environ.get('COLORFGBG', '').rsplit(';', 1)[-1].strip()
    return background in ('7', '15')


class _PinnedLine:
    '''What rich draws for the pinned line: the spinner and the text of the task on top, worked out at each refresh.'''

    def __init__(self, status):
        self.status = status
        self.light = light_background()

    def __rich_console__(self, console_, options):
        from rich.text import Text
        if self.status.hidden:
            return
        try:
            yield firefly_line(self.status.flicker, time.monotonic() - self.status.began, self.status.text(), self.light)
        except Exception:                 # a fault in the drawing must never stop a fit from printing: show the text alone
            yield Text(self.status.text(), style=GLOW)


def firefly_line(fly, seconds, text, light=False):
    '''
    The pinned line at `seconds` into the run: the firefly (a glyph in one of five columns, coloured by how bright its flash is, ADR 0038)
    and the task's `text`, dim in the dark, plain in a flash and bold at its peak. `fly` is a Flicker. Returns a rich Text.
    '''
    from rich.text import Text
    i, column = fly.at(seconds), fly.column(seconds)
    line = Text(no_wrap=True, overflow='ellipsis')
    line.append(' ' * column)
    line.append(_flicker.glyph(i), style=f'bold {_flicker.colour(i, light)}' if i >= 0.6 else _flicker.colour(i, light))
    line.append(' ' * (_flicker.COLUMNS - column))
    weight = _flicker.weight(i)
    line.append(text, style=GLOW if weight == 'normal' else f'{weight} {GLOW}')
    return line


@contextlib.contextmanager
def pinned_status():
    '''Pin the status line for the length of the block (a run); stopped however the block ends, Ctrl-C included.'''
    started = pinned.start()
    try:
        yield pinned
    finally:
        if started:
            pinned.stop()


@contextlib.contextmanager
def pinned_paused():
    '''
    The line is stopped for the block and comes back after it. For `input()`: a prompt is written to whatever
    sys.stdout is, and rich's proxy holds a line that has no newline, so the prompt would not show.
    '''
    was = pinned.running
    if was:
        pinned.stop()           # the tasks and the stage stay in `pinned`, so the line comes back as it was
    try:
        yield
    finally:
        if was:
            pinned.start()


def stage(title):
    '''A rule with `title` on the left, a firefly before it, between two stages of a run (nothing off a terminal).'''
    if active():
        pinned.stage_title = title
        console.print()
        from rich.text import Text
        console.rule(Text.assemble(('✦ ', f'bold {GLOW}'), (title, 'bold')), style=f'dim {GLOW}', align='left')


@contextlib.contextmanager
def waiting(text):
    '''The firefly spinner with `text` while the block runs (nothing off a terminal, and nothing for a block inside another).'''
    if pinned.running:
        with pinned.task(text):
            yield
    elif active() and not _waiting:
        _waiting.append(text)
        try:
            with console.status(f'[{GLOW}]{text}[/]', spinner='firefly', spinner_style=GLOW):
                yield
        finally:
            _waiting.clear()
    else:
        yield          # off a terminal, or inside a spinner already drawn: the outer one keeps going


@contextlib.contextmanager
def progress(title):
    '''
    A firefly spinner on the left of one line that is rewritten in place: `tick(text)` replaces the text after
    `title`. For a stage that does the same thing for many files (a sector of TESS data, a visit), so that the
    terminal shows what is being done now and leaves one summary line after, not one line per file. Nothing is drawn
    off a terminal or inside another spinner, and `tick` then does nothing: the caller prints its summary either way.
    On the pinned line (a run) it is that line's task.
    '''
    if pinned.running:
        with pinned.task(title) as entry:
            yield lambda text: entry.__setitem__(0, f'{title}: {text}')
    elif active() and not _waiting:
        from rich.markup import escape
        _waiting.append(title)
        try:
            with console.status(f'[{GLOW}]{escape(title)}[/]', spinner='firefly', spinner_style=GLOW) as status:
                yield lambda text: status.update(f'[{GLOW}]{escape(title)}: {escape(text)}[/]')
        finally:
            _waiting.clear()
    else:
        yield lambda text: None


@contextlib.contextmanager
def quiet_known_warnings():
    '''
    Leave out three warnings that say nothing about the user's run, for the duration of the block:
    - pandas' DtypeWarning on the archives, whose mixed-type columns are the reference urls nothing reads;
    - pandas' ParserWarning from TransitFit's reading of a filter profile with sep=None (it falls back to
      the python engine, which gives the same table);
    - dynesty's "Specifying slice option while using rwalk sampler or walks option with a slice sampler",
      because Firefly passes both `walks` and `slices` and the unused one is ignored.
    Any other warning is shown as before.
    '''
    from pandas.errors import DtypeWarning, ParserWarning
    # TransitFit's batch workers are new processes (spawn on macOS and Windows), and a new process does not
    # inherit the filters set below, only the environment: so the one warning those workers raise is also
    # put in PYTHONWARNINGS for the duration of the block (run C printed it twice for every pool of workers)
    previous = os.environ.get('PYTHONWARNINGS')
    inherited = 'ignore:Specifying slice option while using rwalk sampler:UserWarning'
    os.environ['PYTHONWARNINGS'] = f'{previous},{inherited}' if previous else inherited
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', category=DtypeWarning)
            warnings.filterwarnings('ignore', category=ParserWarning, message=".*Falling back to the 'python' engine.*")
            warnings.filterwarnings('ignore', category=UserWarning, message='Specifying slice option while using rwalk sampler.*')
            yield
    finally:
        if previous is None:
            os.environ.pop('PYTHONWARNINGS', None)
        else:
            os.environ['PYTHONWARNINGS'] = previous


def quiet(function):
    '''Decorator: run `function` inside quiet_known_warnings (for the helpers that are called on their own,
    such as priors() and mast(); firefly() does it itself). Keeps the name, docstring and signature.'''
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        with quiet_known_warnings():
            return function(*args, **kwargs)
    return wrapper


def say_parts(parts):
    '''
    One line made of (text, style) parts: coloured on a terminal (styles are rich style strings, '' for none), the plain text
    otherwise. Neither reads [brackets] as markup nor highlights numbers. The line is not wrapped by Firefly.
    '''
    if active():
        from rich.text import Text
        console.print(Text.assemble(*[(text, ROLE_STYLES.get(style, style)) for text, style in parts]), highlight=False, soft_wrap=True)
    else:
        print(''.join(text for text, _ in parts))


def say(text=''):
    '''
    Print one message on one line. rich's print wraps at the console width (80 in a log) and reads
    [brackets] as markup, which cut the lines of a run in two; this does neither.
    '''
    print(text)


def match_line(query, highest, ratios):
    '''
    The one line that says which planet a name was matched to. `highest` is (name, score) of the best match
    and `ratios` every (name, score), best first, as ArchiveCatalog.search gives them. An exact match is
    only named; otherwise the line says what it was matched from, how close, and the next three.
    '''
    name, score = highest
    if score == 100:
        return f'Target: {name}.'
    also = ', '.join(f'{n} ({s}%)' for n, s in ratios[1:4])
    return (f"Target: {name}, the closest match to '{query}' ({score}%)"
            + (f'; also close: {also}.' if also else '.'))


def plural(n, word, many=None):
    '''"1 light curve", "3 light curves" (`many` for an irregular plural).'''
    return f'{n} {word if n == 1 else (many or word + "s")}'


def tess_found_line(exoplanet, tic, cadence, hlsp, sectors):
    '''The one line for the TESS light curves MAST returned.'''
    sectors = sorted(int(s) for s in sectors)
    return (f'MAST: {plural(len(sectors), "TESS light curve")} for {exoplanet} (TIC {tic}), '
            f'{cadence:g} s cadence, {hlsp}, sector{"" if len(sectors) == 1 else "s"} {sector_ranges(sectors)}.')


def sector_ranges(sectors):
    '''[1, 2, 3, 7] -> "1-3, 7".'''
    from .curves import ranges
    return ranges(sectors)


def jwst_found_line(exoplanet, found):
    '''The one line for the JWST products MAST returned (`found` is a DataFrame), or the count if several.'''
    if found.empty:
        return f'MAST: no JWST products for {exoplanet}.'
    if len(found) == 1:
        row = found.iloc[0]
        return (f'MAST: 1 JWST product for {exoplanet}: {row["instrument_name"]} {row["filters"]}, '
                f'proposal {row["proposal_id"]}.')
    return f'MAST: {len(found)} JWST products for {exoplanet}.'


def sector_of(path):
    '''"sector 50" from a TESS light curve's file name (...-s0050-...), or None.'''
    m = re.search(r'-s(\d{4})-', str(path))
    return f'sector {int(m[1])}' if m else None


def quality_mask_line(records, bitmask):
    '''
    What the quality mask removed, over every file together. `records` is a list of (label, removed, total) per
    file. Gives the totals, the share and, if there are several files, the lowest and highest share of one file.
    '''
    removed = sum(r for _, r, _ in records)
    total = sum(t for _, _, t in records)
    share = 100 * removed / total if total else 0.
    line = (f"Quality mask '{bitmask}': removed {removed} of {total} cadences ({share:.1f}%) "
            f"in {plural(len(records), 'file')}")
    shares = [(100 * r / t, label) for label, r, t in records if t]
    if len(shares) > 1:
        low, high = min(shares), max(shares)
        line += f' (from {low[0]:.1f}% in {low[1]} to {high[0]:.1f}% in {high[1]})'
    return line + '.'



@contextlib.contextmanager
def quiet_astroquery():
    '''astroquery logs "Downloading URL <the whole url> to <path>" for every file, which a terminal cuts off; leave it out.'''
    from astroquery import log as astroquery_log
    previous = astroquery_log.level
    astroquery_log.setLevel('WARNING')
    try:
        yield
    finally:
        astroquery_log.setLevel(previous)


def curve_table(rows, n_filters=None):
    '''
    The lines that list the curves of a run by filter. `rows` is a list of (label, curves, points) for the
    filters that have curves and `n_filters` the number of filters the run asked for (default: the same).
    Columns are aligned to the longest label, capped at 34 characters so that the lines stay under 80 columns.
    '''
    n_filters = len(rows) if n_filters is None else n_filters
    width = min(34, max(len(label) for label, _, _ in rows))
    of = f'{len(rows)} of {n_filters}' if len(rows) != n_filters else f'{n_filters}'
    lines = [f'Light curves: {sum(c for _, c, _ in rows)} in {of} filter{"" if n_filters == 1 else "s"}.']
    for label, curves, points in rows:
        shown = label if len(label) <= width else label[:width - 1] + '~'
        lines.append(f'  {shown:<{width}}  {plural(curves, "curve"):>9}  {points:>6} points')
    return lines


# What TransitFit prints for every filter and batch that says nothing about this run
TRANSITFIT_BOILERPLATE = (
    'Initialising LDTK. If stuck here, please check the cache path',
    'This may take some time as we may need to download files...',
    'If this does not work, please try running the code again without coupled mode.',
    'Downloading complete.',
)


# TransitFit's own progress messages: said on the terminal by nobody who is running a fit, and kept in transitfit.log (ADR 0038)
TRANSITFIT_CHATTER = re.compile(
    r'^(Extracting results dict|Combining results dicts|Calculating best values for this run|Quicksaving (best results|full results|priors) to |'
    r'Saving (full results\.\.\.|full results to |summary results to |final results|final light curves|filter \d+ quicklooks)|Plotting (batch \d+ samples|final curves)|'
    r'Results saved|Initialising best (fit|batman) model|filter files detected|Sampler time: |Phase plot saved to |Data file saved to |'
    r'Running dynesty on \d+ cores for this batch\.)')

_terminals = []          # the real terminal while TransitFit runs (transitfit_output sets it): where bars are drawn
_main = []               # the pid of the process that owns the terminal: a worker never draws


def clock(seconds):
    '''73 -> "1:13", 4000 -> "1:06:40".'''
    seconds = int(max(seconds, 0))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f'{hours}:{minutes:02d}:{secs:02d}' if hours else f'{minutes}:{secs:02d}'


def sampler_text(n, total, elapsed, postfix):
    '''
    The line a nested-sampling bar shows, from iterations done `n`, the sampler's own estimate of the total (or None),
    seconds `elapsed` and dynesty's postfix string ("bound: 3 | nc: 2 | eff(%): 1.9 | logz: -2864.6 | dlogz: 651.1 > 0.8").
    Short enough for 80 columns with the spinner in front, so that dlogz, the number that says how near the end is,
    is not cut off.
    '''
    known = bool(total and total > n and n >= 500)      # early on the sampler's own estimate of the total is wild
    parts = [f'Sampling {100 * n / total:.0f}%' if known else 'Sampling',
             f'{n:,} it' if known else f'{n:,} iterations', f'{clock(elapsed)} elapsed']
    if known and elapsed > 0:
        parts.append(f'{clock(elapsed * (total - n) / n)} left')
    dlogz = re.search(r'dlogz:\s*([-\d.eE+]+)\s*>\s*([-\d.eE+]+)', postfix)
    if dlogz:
        parts.append(f'dlogz {float(dlogz[1]):.3g} → {float(dlogz[2]):.2g}')
    return ' · '.join(parts)


class _BarLine:
    '''What rich draws for a FireflyBar: the spinner, with the text worked out at every refresh.'''

    def __init__(self, bar):
        from rich.spinner import Spinner
        self.bar, self.spinner = bar, Spinner('firefly', style=GLOW)

    def __rich_console__(self, console_, options):
        from rich.text import Text
        self.spinner.text = Text(self.bar.text(), style=GLOW)
        yield self.spinner


class FireflyBar:
    '''
    Stands in for the tqdm bar of dynesty's nested sampler (ADR 0018): the same few methods (n, total, update,
    set_postfix_str, close), but the line is the firefly spinner with the iterations, the time, an estimate of what is
    left and dynesty's dlogz and efficiency, rewritten in place. It draws only in the process that owns the terminal
    (not in a forked worker), only on a terminal, and leaves one line when it closes: iterations, time, logz.
    Off a terminal nothing is drawn and that one line is all a log gets, instead of a line per update.
    '''

    def __init__(self, total=None, initial=0, **ignored):
        self.n, self.total, self.postfix = initial, total, ''
        self.initial = initial
        self.started = time.monotonic()
        self.live, self.closed = None, False
        self.mine = bool(_main) and os.getpid() == _main[0]
        target = _terminals[-1] if _terminals else None
        self.entry = None
        if self.mine and pinned.running:
            self.entry = [self.text]                  # the pinned line asks for the text at each refresh
            pinned.stack.append(self.entry)
        elif self.mine and target is not None and active() and not _waiting and target.isatty():
            from rich.live import Live
            self.live = Live(_BarLine(self), console=Console(file=target, force_terminal=True,
                                                             color_system=console.color_system, width=console.width),
                             transient=True, refresh_per_second=8, redirect_stdout=False, redirect_stderr=False)
            _waiting.append('bar')
            self.live.start(refresh=True)

    def text(self):
        return sampler_text(self.n, self.total, time.monotonic() - self.started, self.postfix)

    def update(self, n=1):
        self.n += n

    def set_postfix_str(self, s='', refresh=True):
        self.postfix = s

    def set_description(self, *args, **kwargs):
        pass

    def refresh(self, *args, **kwargs):
        pass

    def close(self):
        if self.closed:
            return
        self.closed = True
        if self.entry is not None:
            if self.entry in pinned.stack:
                pinned.stack.remove(self.entry)
            self.entry = None
        if self.live is not None:
            try:
                self.live.stop()
            finally:
                self.live = None
                if _waiting and _waiting[-1] == 'bar':
                    _waiting.pop()
        if self.mine and self.n > self.initial:
            logz = re.search(r'\blogz:\s*([-\d.eE+]+)', self.postfix)
            sys.stdout.write(f"Sampling done: {self.n:,} iterations in {clock(time.monotonic() - self.started)}"
                             + (f', logz {logz[1]}' if logz else '') + '.\n')

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


class LdtkSpinner:
    '''
    The firefly spinner for the time LDTk (limb darkening) takes, drawn on `target`, the real terminal, while
    TransitFitOutput holds sys.stdout. It has a console of its own on `target` and does not redirect stdout, so
    nothing it draws passes through the filter. Everything is a no-op off a terminal, in a plain run, or inside
    another spinner; `start`, `update` and `stop` then return False and the caller keeps the text it would have printed.
    '''

    def __init__(self, target):
        self.target, self.live, self.spinner, self.console, self.entry = target, None, None, None, None

    def usable(self):
        return pinned.running or (active() and (self.live is not None or not _waiting))

    def start(self, text):
        if not self.usable():
            return False
        if self.live is not None:
            return self.update(text)
        if pinned.running:
            self.entry = [text]
            pinned.stack.append(self.entry)
            self.live = self.entry                    # something that is not None: the task is on the pinned line
            return True
        from rich.live import Live
        from rich.spinner import Spinner
        from rich.text import Text
        self.console = Console(file=self.target, force_terminal=True, color_system=console.color_system,
                               width=console.width)
        self.spinner = Spinner('firefly', text=Text(text, style=GLOW), style=GLOW)
        self.live = Live(self.spinner, console=self.console, transient=True, refresh_per_second=12,
                         redirect_stdout=False, redirect_stderr=False)
        _waiting.append('LDTk')
        self.live.start(refresh=True)
        return True

    def update(self, text):
        if self.live is None:
            return False
        if self.entry is not None:
            self.entry[0] = text
            return True
        from rich.text import Text
        self.spinner.update(text=Text(text, style=GLOW))
        return True

    def stop(self):
        if self.live is None:
            return False
        if self.entry is not None:
            if self.entry in pinned.stack:
                pinned.stack.remove(self.entry)
            self.entry, self.live = None, None
            return True
        try:
            self.live.stop()
        finally:
            self.live = None
            if _waiting and _waiting[-1] == 'LDTk':
                _waiting.pop()
        return True


class TransitFitOutput:
    '''
    A stand-in for sys.stdout while TransitFit runs. A line is passed on as soon as it is complete (a
    partial line is held only until its newline or the next flush), except for:
      - the LDTk boilerplate in TRANSITFIT_BOILERPLATE, which is dropped;
      - each "Priors: ... Total N fitting parameters" block (about 25 lines for every filter), which is
        written in full to `log_path` and replaced by one line saying how many parameters and epochs.
    Nothing else is changed, so a message TransitFit adds later still shows.
    '''

    def __init__(self, target, log_path, watch=None):
        self.target, self.log_path, self.watch = target, log_path, watch
        self.chatter_path = os.path.join(os.path.dirname(log_path), 'transitfit.log')
        self.chatter = 0              # lines of TransitFit's own messages kept in the file and not shown
        self.partial = ''
        self.block = None
        self.ldtk = LdtkSpinner(target)
        self.download = None          # (files, MB) LDTk said it would download, for the summary line

    def write(self, text):
        self.partial += text
        while '\n' in self.partial:
            line, self.partial = self.partial.split('\n', 1)
            self.line(line)
        return len(text)

    def flush(self):
        if self.partial and self.block is None:
            self.target.write(self.partial)
            self.partial = ''
        self.target.flush()

    def line(self, line):
        pinned.show()               # the parent prints again, so the workers are done
        if self.block is not None:
            self.block.append(line)
            if line.startswith('Total ') and 'fitting parameters' in line:
                self.end_block()
        elif line.strip() == 'Priors:':
            self.finish_ldtk()
            self.block = [line]
        elif line.strip().startswith('Initialising LDTK'):
            self.ldtk.start('Limb darkening (LDTk): setting up the filters')
        elif line.strip() == 'Downloading complete.':
            # the profiles are built after this, which takes a while and prints nothing: the spinner goes on
            if not self.ldtk.update('Limb darkening (LDTk): building the profiles'):
                self.download = None
        elif line.strip() in TRANSITFIT_BOILERPLATE:
            return
        elif TRANSITFIT_CHATTER.match(line.strip()):
            self.keep(line)
            return
        elif self.ldtk_size(line):
            return
        elif re.match(r'TransitFit is spawning n_procs = \d+ processes', line.strip()):
            n = re.search(r'n_procs = (\d+)', line)[1]
            self.finish_ldtk()
            if self.watch is not None:
                self.watch.expect(n)
                self.target.write(f'Sampling the batches in {n} processes; what they print is in {self.relative(self.watch.folder)}.\n')
            else:
                self.target.write(f'Sampling the batches in {n} processes (the progress of each is not shown).\n')
            return
        elif not line.strip() and self.ldtk.live is not None:
            return          # the blank lines between LDTk's messages
        else:
            self.finish_ldtk()
            self.target.write(line + '\n')
    def keep(self, line):
        '''A line of TransitFit's own messages: written to transitfit.log and counted, not shown.'''
        self.chatter += 1
        try:
            with open(self.chatter_path, 'a') as f:
                f.write(line + '\n')
        except OSError:
            pass

    @staticmethod
    def relative(path):
        '''A path as the user will find it from where they ran Firefly: relative to the current folder if it is inside it.'''
        here = os.getcwd() + os.sep
        return path[len(here):] if path.startswith(here) else path

    def finish_ldtk(self):
        """The first line that is not LDTk's ends its spinner and leaves one summary line if it downloaded."""
        if self.ldtk.stop() and self.download:
            files, size = self.download
            self.target.write(f'Limb darkening (LDTk): downloaded {files} files ({size:.0f} MB).\n')
        self.download = None

    def ldtk_size(self, line):
        """'Need to download 240 files, approximately 163.44 MB' goes to the spinner when there is one."""
        m = re.match(r'\s*Need to download (\d+) files, approximately ([\d.]+) MB', line)
        if not m:
            return False
        if self.ldtk.update(f'Limb darkening (LDTk): downloading {m[1]} files ({float(m[2]):.0f} MB)'):
            self.download = (int(m[1]), float(m[2]))
            return True
        return False          # no spinner (a log, a pipe): the line says how much will be downloaded

    def end_block(self):
        block, self.block = self.block, None
        epochs = next((l.split(':', 1)[1].strip() for l in block if l.startswith('n epochs:')), '?')
        total = block[-1].split()[1]
        try:
            with open(self.log_path, 'a') as f:
                f.write('\n'.join(block) + '\n\n')
        except OSError:
            pass
        self.target.write(f'  {total} fitting parameters, {epochs} epoch{"" if epochs == "1" else "s"}.\n')

    def close(self):
        '''Stop the LDTk spinner and pass on whatever is left, including an unfinished block, unchanged.'''
        pinned.show()
        self.finish_ldtk()
        if self.block is not None:
            self.target.write('\n'.join(self.block) + '\n')
            self.block = None
        if self.partial:
            self.target.write(self.partial)
            self.partial = ''
        if self.chatter:
            self.target.write(f"TransitFit's own messages ({plural(self.chatter, 'line')}) are in {self.relative(self.chatter_path)}.\n")
            self.chatter = 0
        self.target.flush()

    def __getattr__(self, name):
        return getattr(self.target, name)


@contextlib.contextmanager
def transitfit_output(log_path, keep_main=False):
    '''
    Run the block with TransitFit's printing condensed by TransitFitOutput (see there), and with its progress bars
    replaced: dynesty's tqdm bar by a FireflyBar, LDTk's by nothing, and, through TQDM_DISABLE, those of the worker
    processes TransitFit starts, which would otherwise print over each other. `keep_main` says that a worker must import the user's
    script (a detrending model is defined in it); otherwise it does not, so that the script needs no `__main__` guard (ADR 0044).
    '''
    import types
    original = sys.stdout
    folder = os.path.join(os.path.dirname(log_path), 'worker_logs')
    watch = WorkerWatch(folder, original, pinned)
    sys.stdout = filtered = TransitFitOutput(original, log_path, watch)
    _terminals.append(original)
    _main.insert(0, os.getpid())
    previous_env = os.environ.get('TQDM_DISABLE')
    os.environ['TQDM_DISABLE'] = '1'
    try:
        import dynesty.utils as dynesty_utils
        kept_bar = dynesty_utils.tqdm
        dynesty_utils.tqdm = types.SimpleNamespace(tqdm=FireflyBar)
    except Exception:           # dynesty without a tqdm hook: its own bar stays
        dynesty_utils, kept_bar = None, None
    try:
        with quiet_ldtk_bars(), quiet_pools(folder, watch, keep_main):
            try:
                yield
            finally:
                filtered.close()
                sys.stdout = original
    finally:
        if dynesty_utils is not None:
            dynesty_utils.tqdm = kept_bar
        if previous_env is None:
            os.environ.pop('TQDM_DISABLE', None)
        else:
            os.environ['TQDM_DISABLE'] = previous_env
        _terminals.pop()
        _main.pop(0)


@contextlib.contextmanager
def transitfit_figures():
    '''
    TransitFit makes a figure for every plot and never closes it, so a fit with many filters passes matplotlib's
    "More than 20 figures have been opened" RuntimeWarning. The figures cannot be closed from outside while it runs;
    the limit that warns is lifted for the length of the block (matplotlib's own control, rcParams
    figure.max_open_warning) and every figure it left open is closed afterwards.
    '''
    import matplotlib
    import matplotlib.pyplot as plt
    previous = matplotlib.rcParams['figure.max_open_warning']
    matplotlib.rcParams['figure.max_open_warning'] = 0
    try:
        yield
    finally:
        matplotlib.rcParams['figure.max_open_warning'] = previous
        plt.close('all')


@contextlib.contextmanager
def quiet_progress_bars():
    '''
    astropy and astroquery draw a download progress bar (blue "=====>" with an ETA) whenever sys.stdout is a terminal,
    and inside the firefly spinner sys.stdout is rich's proxy of the terminal, so every update of the bar became a
    line of its own. For the block, sys.stdout is a stand-in that is not a terminal (astropy then draws nothing) while
    rich's console is pointed at the real terminal, so the spinner keeps going. Nothing off a terminal: there astropy
    is already silent.
    '''
    import sys
    if not active():
        yield
        return
    real, kept_file, kept_stdout = console.file, console._file, sys.stdout
    console._file = real
    sys.stdout = io.StringIO()
    try:
        yield
    finally:
        sys.stdout = kept_stdout
        console._file = kept_file


@contextlib.contextmanager
def quiet_ldtk_bars():
    '''
    LDTk draws two tqdm bars when it downloads its files ("Updating server file list", "LDTk downloading uncached
    files"), one line per update in a log. They are replaced by the spinner and the one-line summary, so for the
    block ldtk's own `tqdm` is the real one with disable=True (the same class, so `with tqdm(...) as bar` still works).
    '''
    try:
        import ldtk.client as client
    except Exception:           # LDTk not importable: nothing to silence
        yield
        return
    from tqdm.auto import tqdm
    kept = client.tqdm
    client.tqdm = functools.partial(tqdm, disable=True)
    try:
        yield
    finally:
        client.tqdm = kept
