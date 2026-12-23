"""
Colour for what a run prints on a terminal (ADR 0038): one style per kind of line, chosen by the line itself.

Seven roles, each with one meaning and each also said in words, so that nothing is lost in a log, a pipe or under NO_COLOR:
dim (labels, borders, the supporting lines), plain (a value), bold (a title or a result), note (cyan: something Firefly changed
or measured for the user), good (green: a check passed), warn (yellow: look at this) and error (red).

`LineStyler` decides the style of a line (it remembers a little: where it is in a table, whether a warning paragraph or a
traceback is still going). `RoleProxy` stands in for sys.stdout and sys.stderr while the pinned status line is up and prints
each complete line through the console with its style, as rich's own stdout proxy does, but without its repr highlighting
(which coloured the 43 of "WASP-43 b") and without reading [brackets] as markup. Nothing here runs off a terminal.
"""
import re

ROLES = {'dim': 'dim', 'bold': 'bold', 'note': 'cyan', 'good': 'green', 'warn': 'bold yellow', 'warn_text': 'yellow',
         'error': 'red'}

# (pattern, role) in order; the first that matches a line is used
RULES = (
    (re.compile(r'^(Could not|Unable to|No data ephemeris|Missing values|Archives:|Widened the|The period measured from the data is no more precise)'), 'warn_text'),
    (re.compile(r'^(Window:|Levels:|The predicted time of the transit is uncertain by |Ephemeris priors:|Ephemeris from|\S.* predicts the transit|Priors on P and t0 |Prior on |Curve sampling|curve_sample )'), 'note'),
    (re.compile(r'^Light curves: .* all used\.|^Transit in the data: '), 'good'),
    (re.compile(r'^A new target has been fully retrieved'), 'good'),
    (re.compile(r'^Priors generated from |^Priors located at|^Target: '), 'bold'),
    (re.compile(r'^(a = .* a/R\* = |Splitting up the lightcurves|Generating quick plots|Split curve quick plots|Quality mask |Starting transitfit|'
                r'Running pre-folding|Running folded|Filter \d+ of|Running batch|  \d+ fitting parameters|Sampling done|Sampling the batches|'
                r'Passing \d+ curves|Data location:|Saving |Folding light curves|Searching MAST|Query from MAST)'), 'dim'),
    (re.compile(r'^(/|~/)'), 'dim'),
)


class LineStyler:
    '''The rich style string of each line, for lines given in order: `LineStyler().style(line)` ('' for a plain line).'''

    def __init__(self):
        self.table = 0            # 0 outside a table; 1 after the top border (the next row is the header); 2 in the body
        self.paragraph = None     # the role of the warning or the traceback that is going on, until a blank line

    def style(self, line):
        '''The style of `line`, a complete line without its newline: a rich style string, '' for none.'''
        if not line.strip():
            self.paragraph = None
            return ''
        if line.startswith('Traceback (most recent call last)'):
            self.paragraph = 'error'
        elif line.startswith('Warning'):
            self.paragraph = 'warn_text'
            return ROLES['warn']
        if self.paragraph == 'warn_text' and not any(p.search(line) for p, _ in RULES):
            return ROLES[self.paragraph]          # the rest of a warning, until a blank line or a line of another kind
        if self.paragraph == 'error':
            return ROLES[self.paragraph]
        self.paragraph = None
        if line.startswith(('+-', '|-')) and line.rstrip().endswith(('+', '|')):
            if line.startswith('+-'):
                self.table = 0 if self.table else 1
            return ROLES['dim']
        if line.startswith('| ') and line.rstrip().endswith('|') and self.table:
            if self.table == 1:
                self.table = 2
                return ROLES['bold']
            return ROLES['dim'] if re.match(r'^\|[^|]*\| (fixed|-)\s*\|', line) else ''
        self.table = 0
        for pattern, role in RULES:
            if pattern.search(line):
                return ROLES[role]
        return ''


class RoleProxy:
    '''
    A stand-in for sys.stdout or sys.stderr that prints each complete line through `console` in the style `LineStyler` gives it.
    `rich_proxied_file` tells the console what the real stream is, so that it does not write into the proxy again.
    '''

    def __init__(self, console, stream, styler=None):
        self.console, self.stream, self.styler = console, stream, styler or LineStyler()
        self.rich_proxied_file = stream
        self.buffer = ''

    def write(self, text):
        if not isinstance(text, str):
            raise TypeError(f'write() argument must be str, not {type(text).__name__}')
        self.buffer += text
        while '\n' in self.buffer:
            line, self.buffer = self.buffer.split('\n', 1)
            self._print(line)
        return len(text)

    def _print(self, line, end='\n'):
        from rich.text import Text
        if '\r' in line:                        # a line that was rewritten in place (a progress bar): what is left is the last version
            line = line.rsplit('\r', 1)[-1]
        if '\x1b' in line:                      # a line that carries colour of its own (a coloured warning): keep it, as rich's proxy did
            text = Text.from_ansi(line)
        else:
            style = self.styler.style(line) if end == '\n' else ''
            pieces = self._words(line) if end == '\n' else [line]
            if len(pieces) > 1:                 # one print per piece, so the style holds on each
                for piece in pieces:
                    self.console.print(Text(piece, style=style), highlight=False, soft_wrap=True)
                return
            text = Text(line, style=style)
        # soft_wrap: the terminal wraps a long line (a path can still be copied whole); rich does not cut it
        self.console.print(text, end=end, highlight=False, soft_wrap=True)

    def _words(self, line):
        '''A prose line longer than the terminal, broken between words, so no word is cut in two (on a terminal only: a pipe keeps one line per message); a table row, a path or a word longer than the line is left to the terminal.'''
        width = self.console.width
        if not self.console.is_terminal or len(line) <= width or line.lstrip()[:1] in ('|', '+') or ' ' not in line.strip():
            return [line]
        import textwrap
        return textwrap.wrap(line, width=width, break_long_words=False, break_on_hyphens=False, replace_whitespace=False) or [line]

    def flush(self):
        '''An unfinished line is printed as it is, with no newline (a prompt).'''
        if self.buffer:
            line, self.buffer = self.buffer, ''
            self._print(line, end='')
        self.stream.flush()

    def isatty(self):
        return self.stream.isatty()

    def __getattr__(self, name):
        return getattr(self.stream, name)
