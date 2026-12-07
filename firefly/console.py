"""
How a run looks in a terminal: a rule between the stages, a flickering firefly while Firefly waits for
a server, and the harmless warnings of other libraries left out.

Rules and the spinner are drawn only on a terminal. In a log file, a pipe or under test nothing is added,
so what programs read is unchanged. NO_COLOR and FIREFLY_PLAIN=1 turn them off too.
"""
import contextlib
import functools
import io
import re
import os
import warnings

from rich import get_console
from rich.spinner import SPINNERS

# a firefly that drifts and flickers: a dim dot, then the bright and the faint star
SPINNERS['firefly'] = dict(interval=170, frames=[
    '·    ', ' ✦   ', '  ✧  ', '   ✦ ', '    ·', '   ✧ ', '  ✦  ', ' ✧   '])
GLOW = 'yellow'

# the console that rich.print uses, so that a spinner and the prints made while it runs share one display
console = get_console()
_waiting = []          # the spinners drawn now: a second one inside the first would be two live displays


def active():
    '''True if rules and the spinner are drawn: a terminal, and neither NO_COLOR nor FIREFLY_PLAIN set.'''
    return console.is_terminal and not (os.environ.get('NO_COLOR') or os.environ.get('FIREFLY_PLAIN'))


def stage(title):
    '''A rule with `title` on the left, a firefly before it, between two stages of a run (nothing off a terminal).'''
    if active():
        console.print()
        console.rule(f'[bold {GLOW}]✦[/] [bold]{title}[/]', style=f'dim {GLOW}', align='left')


@contextlib.contextmanager
def waiting(text):
    '''The firefly spinner with `text` while the block runs (nothing off a terminal, and nothing for a block inside another).'''
    if active() and not _waiting:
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
    '''
    if active() and not _waiting:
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
    Leave out four warnings that say nothing about the user's run, for the duration of the block:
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


class TransitFitOutput:
    '''
    A stand-in for sys.stdout while TransitFit runs. A line is passed on as soon as it is complete (a
    partial line is held only until its newline or the next flush), except for:
      - the LDTk boilerplate in TRANSITFIT_BOILERPLATE, which is dropped;
      - each "Priors: ... Total N fitting parameters" block (about 25 lines for every filter), which is
        written in full to `log_path` and replaced by one line saying how many parameters and epochs.
    Nothing else is changed, so a message TransitFit adds later still shows.
    '''

    def __init__(self, target, log_path):
        self.target, self.log_path = target, log_path
        self.partial = ''
        self.block = None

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
        if self.block is not None:
            self.block.append(line)
            if line.startswith('Total ') and 'fitting parameters' in line:
                self.end_block()
        elif line.strip() == 'Priors:':
            self.block = [line]
        elif line.strip() in TRANSITFIT_BOILERPLATE:
            return
        else:
            self.target.write(line + '\n')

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
        '''Pass on whatever is left, including an unfinished block, unchanged.'''
        if self.block is not None:
            self.target.write('\n'.join(self.block) + '\n')
            self.block = None
        if self.partial:
            self.target.write(self.partial)
            self.partial = ''
        self.target.flush()

    def __getattr__(self, name):
        return getattr(self.target, name)


@contextlib.contextmanager
def transitfit_output(log_path):
    '''Run the block with TransitFit's printing condensed by TransitFitOutput (see there).'''
    import sys
    original = sys.stdout
    sys.stdout = filtered = TransitFitOutput(original, log_path)
    try:
        yield
    finally:
        filtered.close()
        sys.stdout = original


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
