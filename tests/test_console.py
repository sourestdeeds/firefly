"""
The console look (firefly/console.py): rules and the spinner only on a terminal, and the four harmless
warnings left out. Nothing here may change what programs read from a log or a pipe.
"""
import io
import warnings

import pandas as pd
import pytest
from rich.console import Console

import firefly.console as look


@pytest.fixture
def terminal(monkeypatch):
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=True, width=60, color_system=None))
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.delenv('FIREFLY_PLAIN', raising=False)
    return out


@pytest.fixture
def pipe(monkeypatch):
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=False, width=60))
    return out


def test_a_stage_rule_is_drawn_on_a_terminal(terminal):
    look.stage('Fitting')
    text = terminal.getvalue()
    assert '✦ Fitting ✦' in text and '─' in text


def test_nothing_is_written_to_a_pipe_or_a_log(pipe):
    look.stage('Fitting')
    with look.waiting('Asking MAST'):
        pass
    assert pipe.getvalue() == ''


@pytest.mark.parametrize('variable', ['NO_COLOR', 'FIREFLY_PLAIN'])
def test_the_environment_turns_it_off_even_on_a_terminal(terminal, monkeypatch, variable):
    monkeypatch.setenv(variable, '1')
    look.stage('Fitting')
    assert terminal.getvalue() == ''


def test_the_spinner_runs_and_the_block_still_executes(terminal):
    ran = []
    with look.waiting('Reading the archives'):
        ran.append(1)
    assert ran == [1]
    assert 'firefly' in look.SPINNERS and len(look.SPINNERS['firefly']['frames']) == 8


def test_a_spinner_inside_a_spinner_is_one_display(terminal, monkeypatch):
    """The archives are read inside a spinner and download inside another: two live displays at once
    raise an error in some versions of rich, so the inner one must not start."""
    started = []
    real = look.console.status
    monkeypatch.setattr(look.console, 'status', lambda *a, **k: started.append(a[0]) or real(*a, **k))
    with look.waiting('Reading the exoplanet archives'):
        with look.waiting('Downloading the EU archive'):
            assert look._waiting == ['Reading the exoplanet archives']
    assert len(started) == 1 and look._waiting == []


def test_the_spinner_is_released_when_the_block_fails(terminal):
    with pytest.raises(RuntimeError):
        with look.waiting('x'):
            raise RuntimeError('no network')
    assert look._waiting == []
    with look.waiting('y'):          # and a later one still starts
        assert look._waiting == ['y']


def test_the_block_runs_off_a_terminal_too_and_errors_pass_through(pipe):
    with pytest.raises(ValueError, match='boom'):
        with look.waiting('x'):
            raise ValueError('boom')


def emitted(function):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        with look.quiet_known_warnings():
            function()
    return [str(w.message) for w in caught]


def test_the_four_known_warnings_are_left_out_and_others_are_not():
    def noise():
        warnings.warn('mixed types', pd.errors.DtypeWarning)
        warnings.warn("Falling back to the 'python' engine because the 'c' engine does not support sep=None",
                      pd.errors.ParserWarning)
        warnings.warn('Specifying slice option while using rwalk sampler or  walks option with a slice '
                      'sampler does not make sense')
        warnings.warn('a warning about something else')
        warnings.warn('another ParserWarning', pd.errors.ParserWarning)
    assert emitted(noise) == ['a warning about something else', 'another ParserWarning']


def test_the_filters_do_not_outlive_the_block():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        with look.quiet_known_warnings():
            pass
        warnings.warn('mixed types', pd.errors.DtypeWarning)
    assert len(caught) == 1


def test_a_run_does_not_print_the_exact_match_warning_twice(monkeypatch, capsys):
    """The closest-match notice is printed once (it was also raised as a UserWarning)."""
    import firefly.archive as archive
    import firefly.auto_retrieval as auto
    from types import SimpleNamespace
    monkeypatch.setattr(archive, 'catalog', SimpleNamespace(
        load=lambda: None, search=lambda name: (('HAT-P-26 b', 82), [('HAT-P-26 b', 82), ('HAT-P-2 b', 75)])))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        assert auto._auto_input_check('hatp26b', 1) == 'HAT-P-26 b'
    assert caught == [] and capsys.readouterr().out.count('Exact match not found') == 1


def test_the_standalone_helpers_are_quiet_and_keep_their_signature():
    import inspect

    import firefly
    assert list(inspect.signature(firefly.priors).parameters) == [
        'exoplanet', 'archive', 'save', 'user', 'auto', 'fit_ttv']
    assert list(inspect.signature(firefly.mast).parameters) == ['exoplanet']
    assert firefly.priors.__name__ == 'priors' and 'TESS time-series product' in firefly.mast.__doc__

    @look.quiet
    def noisy():
        warnings.warn('mixed types', pd.errors.DtypeWarning)
        warnings.warn('something else')
        return 7
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        assert noisy() == 7
    assert [str(w.message) for w in caught] == ['something else']
