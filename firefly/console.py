"""
How a run looks in a terminal: a rule between the stages, a flickering firefly while Firefly waits for
a server, and the harmless warnings of other libraries left out.

Rules and the spinner are drawn only on a terminal. In a log file, a pipe or under test nothing is added,
so what programs read is unchanged. NO_COLOR and FIREFLY_PLAIN=1 turn them off too.
"""
import contextlib
import functools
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
    '''A rule with `title` between two stages of a run (nothing off a terminal).'''
    if active():
        console.print()
        console.rule(f'[bold {GLOW}]✦[/] [bold]{title}[/] [bold {GLOW}]✦[/]', style=f'dim {GLOW}')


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
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', category=DtypeWarning)
        warnings.filterwarnings('ignore', category=ParserWarning, message=".*Falling back to the 'python' engine.*")
        warnings.filterwarnings('ignore', category=UserWarning, message='Specifying slice option while using rwalk sampler.*')
        yield


def quiet(function):
    '''Decorator: run `function` inside quiet_known_warnings (for the helpers that are called on their own,
    such as priors() and mast(); firefly() does it itself). Keeps the name, docstring and signature.'''
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        with quiet_known_warnings():
            return function(*args, **kwargs)
    return wrapper
