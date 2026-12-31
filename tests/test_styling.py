import re
"""Colour roles for the lines of a run (ADR 0038): which style each kind of line gets, and the proxy that prints them."""
import io

import pytest
from rich.console import Console

from firefly.console.styling import LineStyler, RoleProxy


def styles(*lines):
    s = LineStyler()
    return [s.style(l) for l in lines]


def test_the_kinds_of_line_get_their_roles():
    assert styles('Warning: Filter TESS: 76 of 122 curves are wrong') == ['bold yellow']
    assert styles('Window: +-2.9 h (0.15 of the orbit) around each transit, not +-7.0 h: a longer one') == ['cyan']
    assert styles('Ephemeris from ExoClock (Kokori et al. 2025): P = 0.81 +- 1e-08 d') == ['cyan']
    assert styles('NASA predicts the transit 6.0 min from ExoClock at the data') == ['cyan']
    assert styles('Light curves: 138 generated, all used.') == ['green']
    assert styles('Light curves: 138 generated, 14 used (curve_sample 0.1).') == ['']
    assert styles('Priors generated from the NASA Archive for WASP-43 b (TIC 36734222).') == ['bold']
    assert styles('Quality mask \'default\': removed 7897 of 94510 cadences (8.4%)') == ['dim']
    assert styles('Could not compare the ephemerides (ValueError()); NASA is used.') == ['yellow']
    assert styles('Passing 14 curves in 1 filter to TransitFit: nlive 500, 1 process.') == ['dim']
    assert styles('Target: WASP-43 b.', 'something else') == ['bold', '']


def test_a_table_has_a_bold_header_dim_borders_and_dim_fixed_rows():
    table = ['+-----------+--------------+',
             '| Parameter | Distribution |',
             '|-----------+--------------|',
             '| P         | gaussian     |',
             '| ecc       | fixed        |',
             '| t14       |              |',
             '+-----------+--------------+',
             'After the table.']
    assert styles(*table) == ['dim', 'bold', 'dim', '', 'dim', '', 'dim', '']
    # a row after the closing border, with no table open, is not a header
    assert styles('+--+', '| a |', '+--+', '| stray |') == ['dim', 'bold', 'dim', '']
    # a second table starts again with its own header
    assert styles(*table, *table)[8:] == ['dim', 'bold', 'dim', '', 'dim', '', 'dim', '']


def test_a_warning_paragraph_and_a_traceback_keep_their_colour_to_the_blank_line():
    out = styles('Warning: the fit is not to be trusted', 'The likely cause is the wide prior (ADR 0040).', 'and one more line of it', '', 'Window: +-2.9 h')
    assert out == ['bold yellow', 'yellow', 'yellow', '', 'cyan']
    # a line of another kind ends the warning even with no blank line
    assert styles('Warning: x', 'continued', 'Light curves: 3 generated, all used.', 'plain') == ['bold yellow', 'yellow', 'green', '']
    out = styles('Traceback (most recent call last):', '  File "x.py", line 1, in <module>', 'ValueError: no', '', 'Target: X.')
    assert out == ['red', 'red', 'red', '', 'bold']


def make(width=60, terminal=True):
    out = io.StringIO()
    console = Console(file=out, force_terminal=terminal, width=width, color_system='standard' if terminal else None)
    return console, out


def test_the_proxy_prints_whole_lines_in_their_style_without_markup_or_highlighting():
    console, out = make()
    proxy = RoleProxy(console, io.StringIO())
    proxy.write('Window: +-2.9 h [x] in 43 b\nTarget: WASP-43 b.\n')
    text = out.getvalue()
    assert '\x1b[36mWindow: +-2.9 h [x] in 43 b\x1b[0m' in text          # cyan, the bracket kept, the number not coloured separately
    assert '\x1b[1mTarget: WASP-43 b.\x1b[0m' in text
    assert text.count('\x1b[') == 4                                         # one style opened and closed per line, nothing else


def test_a_line_is_printed_once_whole_however_the_writes_cut_it_and_a_partial_line_waits_for_flush():
    console, out = make()
    proxy = RoleProxy(console, io.StringIO())
    for piece in ('Light cur', 'ves: 3 gene', 'rated, all used.', '\nnext', ' line'):
        proxy.write(piece)
    assert out.getvalue().count('\n') == 1 and 'Light curves: 3 generated, all used.' in out.getvalue()
    proxy.flush()
    assert out.getvalue().endswith('next line') and out.getvalue().count('\n') == 1


def test_a_long_line_is_not_cut_by_the_proxy_and_a_pipe_has_no_escape_codes():
    console, out = make(width=80, terminal=False)
    proxy = RoleProxy(console, io.StringIO())
    long = 'Window: ' + 'word ' * 30 + '[x]'
    path = '/Users/someone/DEV/firefly-runs/a-very-long-folder-name/firefly_runs/WASP-43 b/plots/posteriors/filter_0_plots/unfolded/batch_0_samples.png'
    proxy.write(long + '\n' + path + '\n')
    assert '\x1b' not in out.getvalue() and out.getvalue() == long + '\n' + path + '\n'    # no newline of the proxy's own in the middle


def test_a_line_with_colour_of_its_own_keeps_it_and_a_rewritten_line_keeps_its_last_version():
    console, out = make()
    proxy = RoleProxy(console, io.StringIO())
    seen = []
    real = console.print
    console.print = lambda text, **k: (seen.append(text), real(text, **k))[1]
    proxy.write('\x1b[31mred warning\x1b[0m and more\n')
    assert '\x1b[31mred warning\x1b[0m and more' in out.getvalue()
    assert seen[0].plain == 'red warning and more'                  # decoded: the codes are style, not characters of the text
    out.truncate(0); out.seek(0)
    proxy.write('Sampling 10%\rSampling 50%\rSampling 100%\n')
    assert 'Sampling 100%' in out.getvalue() and '10%' not in out.getvalue() and '\r' not in out.getvalue()


def test_it_does_not_print_into_itself():
    """The console writes to the real stream: the proxy tells it which (rich_proxied_file)."""
    import sys
    real = io.StringIO()
    console = Console(file=None, force_terminal=True, width=60, color_system=None)
    old = sys.stdout
    sys.stdout = proxy = RoleProxy(console, real)
    try:
        print('Target: X.')
    finally:
        sys.stdout = old
    assert 'Target: X.' in real.getvalue()


def test_the_proxy_passes_other_attributes_to_the_stream():
    s = io.StringIO()
    proxy = RoleProxy(make()[0], s)
    assert proxy.isatty() is False and proxy.getvalue() == ''
    with pytest.raises(TypeError):
        proxy.write(b'bytes')


def test_the_roles_of_a_real_run_are_the_ones_reviewed():
    """The first 50 or so lines and the end of the real output of firefly 0.32.0 on WASP-43 b (tests/fixtures/README.md), with the role
    each line was given when the file was written and read through by eye (tables, notes, the check, the dim supporting lines)."""
    import os
    path = os.path.join(os.path.dirname(__file__), 'fixtures', 'console_roles_wasp43b.tsv')
    rows = [l.rstrip('\n').split('\t', 1) for l in open(path)]
    got = styles(*[line for _, line in rows])
    assert [g or '-' for g in got] == [role for role, _ in rows]
    roles = {role for role, _ in rows}
    assert {'bold', 'dim', 'cyan', 'green', 'yellow', '-'} <= roles          # every kind of line is in the fixture


def test_on_a_terminal_a_long_prose_line_breaks_between_words_and_a_path_or_table_row_is_left_whole():
    console, out = make(width=60)
    proxy = RoleProxy(console, io.StringIO())
    prose = 'Window: ' + ' '.join(['secondary'] * 6)
    path = '/Users/someone/DEV/firefly-runs/a-very-long-folder-name/firefly_runs/WASP-43b/plots/posteriors/batch_0.png'
    row = '| ' + 'x' * 70 + ' |'
    proxy.write(prose + '\n' + path + '\n' + row + '\n')
    plain = re.sub(r'\x1b\[[0-9;]*m', '', out.getvalue()).split('\n')
    assert all(len(l) <= 60 for l in plain[:2]) and ' '.join(plain[:2]) == prose and all(l.split()[0] in ('Window:', 'secondary') for l in plain[:2])
    assert '\x1b[36mWindow' in out.getvalue() and out.getvalue().count('\x1b[36m') == 2          # the style holds on both pieces
    assert path in plain and row in plain
