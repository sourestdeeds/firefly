"""The firefly line and the colour of a run's text on a terminal (ADR 0038)."""
import io
import sys

import pytest
from rich.console import Console

import firefly.console as look
from firefly.console import flicker


@pytest.fixture
def colour(monkeypatch):
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=True, width=100, color_system='standard'))
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.delenv('FIREFLY_PLAIN', raising=False)
    monkeypatch.setattr(look, 'pinned', look.PinnedStatus())
    yield out
    look.pinned.stop()


class Fixed:
    """A firefly stuck at one intensity and column."""
    def __init__(self, i, column=2):
        self.i, self.col = i, column

    def at(self, t):
        return self.i

    def column(self, t):
        return self.col


def test_the_line_is_a_glyph_in_its_column_and_the_text_after_five_columns():
    line = look.firefly_line(Fixed(1.0, column=3), 12.0, 'Fitting · Sampling 38%')
    assert line.plain == '   ✦  Fitting · Sampling 38%'
    assert line.plain.index('Fitting') == flicker.COLUMNS + 1
    assert look.firefly_line(Fixed(0.0, column=0), 0, 'x').plain == '·     x'


def colours(line):
    '''The style of each character of a line.'''
    out = [''] * len(line.plain)
    for s in line.spans:
        out[s.start:s.end] = [str(s.style)] * (s.end - s.start)
    return out


def test_the_glyph_and_the_text_follow_the_intensity():
    def styles(i):
        line = look.firefly_line(Fixed(i), 0, 'task')
        return {line.plain[s.start:s.end]: str(s.style) for s in line.spans}
    dark, flash, peak = styles(0.0), styles(0.5), styles(1.0)
    assert dark['task'] == 'dim yellow' and flash['task'] == 'yellow' and peak['task'] == 'bold yellow'
    assert dark['·'] != peak['✦'] and 'bold' in peak['✦'] and 'bold' not in dark['·']
    assert flicker.colour(1.0) in peak['✦'] and flicker.colour(0.0) in dark['·']


def test_a_light_terminal_gets_the_other_ramp(monkeypatch):
    monkeypatch.setenv('FIREFLY_THEME', 'light')
    assert look._PinnedLine(look.PinnedStatus()).light is True
    line = look.firefly_line(Fixed(1.0), 0, 't', light=True)
    assert flicker.colour(1.0, light=True) in str(line.spans[0].style)


def colours(line):
    '''The style of each character of a line.'''
    out = [''] * len(line.plain)
    for s in line.spans:
        out[s.start:s.end] = [str(s.style)] * (s.end - s.start)
    return out


def test_the_warm_colours_are_only_for_those_who_ask(monkeypatch):
    monkeypatch.delenv('FIREFLY_COLOURS', raising=False)
    assert look._PinnedLine(look.PinnedStatus()).warm is False
    assert {str(s.style) for s in look.firefly_line(Fixed(0.5), 0, 'task').spans if s.end - s.start == 4} == {'yellow'}
    for asked in ('warm', ' WARM '):
        monkeypatch.setenv('FIREFLY_COLOURS', asked)
        assert look._PinnedLine(look.PinnedStatus()).warm is True


def test_warm_the_words_keep_their_colour_and_go_bold_at_the_peak():
    def styles(i):
        return colours(look.firefly_line(Fixed(i), 0, 'task', warm=True))
    dark, peak = styles(0.0), styles(1.0)
    assert dark[-4:] == [flicker.shade(at, 0) for at in range(6, 10)] == styles(0.5)[-4:]
    assert peak[-4:] == ['bold ' + colour for colour in dark[-4:]]
    assert dark[2] == flicker.flash_colour(0.0, 2, 0) and peak[2] == 'bold ' + flicker.flash_colour(1.0, 2, 0)


def test_the_warm_colours_go_from_white_to_red_and_move_to_the_right():
    assert [flicker.warm(k / 4) for k in range(5)] == [*flicker.WARM, flicker.WARM[0]]
    step = flicker.CYCLE / flicker.SPREAD                    # the time in which a colour moves on by one character
    for at in (0, 7, 30):
        moved, here = flicker.shade(at + 1, 100 + step), flicker.shade(at, 100)
        assert all(abs(int(moved[k:k + 2], 16) - int(here[k:k + 2], 16)) <= 1 for k in (1, 3, 5))       # to rounding
    assert flicker.shade(5, 0) == flicker.shade(5, flicker.CYCLE) != flicker.shade(5, flicker.CYCLE / 2)
    line = look.firefly_line(Fixed(0.5), 0, 'x' * flicker.SPREAD, warm=True)
    assert len(set(colours(line)[6:])) > 20 and line.plain.endswith('x' * flicker.SPREAD)
    assert colours(look.firefly_line(Fixed(0.5), 0, 't', light=True, warm=True))[-1] == flicker.shade(6, 0, light=True) != flicker.shade(6, 0)
    assert all(sum(c) < sum(d) for c, d in zip(flicker.WARM_LIGHT, flicker.WARM))


@pytest.mark.parametrize('theme, fgbg, light', [
    (None, None, False), ('light', None, True), ('LIGHT', '15;0', True), ('dark', '0;15', False),       # the setting wins over the hint
    (None, '0;15', True), (None, '0;7', True), (None, '15;0', False), (None, '15;default;0', False), (None, '0;default;15', True),
    (None, 'garbage', False), (None, '', False)])
def test_the_background_is_told_by_the_setting_then_by_colorfgbg_else_dark(monkeypatch, theme, fgbg, light):
    for name, value in (('FIREFLY_THEME', theme), ('COLORFGBG', fgbg)):
        if value is None:
            monkeypatch.delenv(name, raising=False)
        else:
            monkeypatch.setenv(name, value)
    assert look.light_background() is light
    assert look._PinnedLine(look.PinnedStatus()).light is light


def test_the_status_line_draws_whatever_the_time(colour):
    pinned = look.PinnedStatus()
    pinned.stage_title = 'Fitting'
    sink = Console(file=io.StringIO(), force_terminal=True, width=60)
    for t in (0.0, 0.7, 3.14, 99.9):
        pinned.began = look.time.monotonic() - t
        assert len(list(look._PinnedLine(pinned).__rich_console__(sink, sink.options))) == 1


def test_warnings_notes_and_checks_are_coloured_on_a_terminal_and_nothing_else_is_touched(colour):
    with look.pinned_status():
        print('Warning: Filter TESS: 76 of 122 curves are wrong [x] (ADR 0034)')
        print()
        print('Window: +-2.9 h (0.15 of the orbit) around each transit')
        print('Light curves: 138 generated, all used.')
        print('an ordinary line with 43 in it')
    text = look.console.file.getvalue() if hasattr(look.console.file, 'getvalue') else colour.getvalue()
    assert '\x1b[1;33mWarning: Filter TESS: 76 of 122 curves are wrong [x] (ADR 0034)\x1b[0m' in text
    assert '\x1b[36mWindow: +-2.9 h (0.15 of the orbit) around each transit\x1b[0m' in text
    assert '\x1b[32mLight curves: 138 generated, all used.\x1b[0m' in text
    assert 'an ordinary line with 43 in it' in text                  # the 43 is not coloured by rich's highlighter


def test_the_rule_of_a_stage_is_one_run_of_style_with_the_planet_in_it(colour):
    look.stage('WASP-43 b')
    line = [l for l in colour.getvalue().splitlines() if 'WASP' in l][0]
    assert 'WASP-43 b' in line                                       # no escape code inside the name


def test_standard_error_is_coloured_too_and_both_streams_come_back(colour):
    out, err = sys.stdout, sys.stderr
    with look.pinned_status():
        sys.stderr.write('Warning: something on standard error\n')
        assert sys.stdout is not out and sys.stderr is not err
    assert '\x1b[1;33mWarning: something on standard error' in colour.getvalue()
    assert sys.stdout is out and sys.stderr is err


def test_an_unfinished_line_is_printed_when_the_line_is_unpinned(colour):
    with look.pinned_status():
        sys.stdout.write('an unfinished line')
    assert 'an unfinished line' in colour.getvalue()


def test_nothing_is_coloured_off_a_terminal(monkeypatch, capsys):
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=False, width=60))
    monkeypatch.setattr(look, 'pinned', look.PinnedStatus())
    with look.pinned_status() as pinned:
        assert not pinned.running
        print('Warning: plain')
    assert capsys.readouterr().out == 'Warning: plain\n' and '\x1b' not in out.getvalue()


def test_a_fault_in_the_drawing_does_not_stop_a_print(colour, monkeypatch):
    def broken(*a, **k):
        raise RuntimeError('the firefly broke')
    monkeypatch.setattr(look, 'firefly_line', broken)
    with look.pinned_status():
        look.stage('Fitting')
        print('this must still be printed')
    assert 'this must still be printed' in colour.getvalue() and 'Fitting' in colour.getvalue()
