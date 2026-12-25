"""
The console look (firefly/console/): rules and the spinner only on a terminal, and the three harmless
warnings left out. Nothing here may change what programs read from a log or a pipe.
"""
import io
import re
import os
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
    line = [l for l in text.splitlines() if 'Fitting' in l][0]
    assert line.startswith('✦ Fitting ─') and line.rstrip().endswith('─')        # the title on the left, the rule after it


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
    import firefly.prior.archive as archive
    import firefly.auto_retrieval as auto
    from types import SimpleNamespace
    monkeypatch.setattr(archive, 'catalog', SimpleNamespace(
        load=lambda: None, search=lambda name: (('HAT-P-26 b', 82), [('HAT-P-26 b', 82), ('HAT-P-2 b', 75)])))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        assert auto._auto_input_check('hatp26b', 1) == 'HAT-P-26 b'
    out = capsys.readouterr().out
    assert caught == [] and out == ("Target: HAT-P-26 b, the closest match to 'hatp26b' (82%); "
                                    "also close: HAT-P-2 b (75%).\n")


def test_the_match_line_is_one_line_and_names_what_it_matched():
    from firefly.console import match_line
    assert match_line('WASP-39 b', ('WASP-39 b', 100), [('WASP-39 b', 100)]) == 'Target: WASP-39 b.'
    ratios = [('HAT-P-26 b', 82), ('HAT-P-2 b', 75), ('HAT-P-6 b', 75), ('HATS-26 b', 75), ('X', 60)]
    line = match_line('hatp26b', ('HAT-P-26 b', 82), ratios)
    assert line == ("Target: HAT-P-26 b, the closest match to 'hatp26b' (82%); "
                    "also close: HAT-P-2 b (75%), HAT-P-6 b (75%), HATS-26 b (75%).")
    assert match_line('zzz', ('A b', 40), [('A b', 40)]) == "Target: A b, the closest match to 'zzz' (40%)."


def test_the_standalone_helpers_are_quiet_and_keep_their_signature():
    import inspect

    import firefly
    assert list(inspect.signature(firefly.priors).parameters) == [
        'exoplanet', 'archive', 'save', 'user', 'fit_ttv', 'fit_eccentricity',
        'inclination_prior', 'a_prior_width', 'ephemeris', 'transit_only']      # the keyword arguments of ADR 0026, 0025 and 0039, defaults unchanged
    assert list(inspect.signature(firefly.mast).parameters) == ['exoplanet']
    assert firefly.priors.__name__ == 'priors' and 'TESS data available on MAST' in firefly.mast.__doc__

    @look.quiet
    def noisy():
        warnings.warn('mixed types', pd.errors.DtypeWarning)
        warnings.warn('something else')
        return 7
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        assert noisy() == 7
    assert [str(w.message) for w in caught] == ['something else']


def test_the_a_prior_is_also_given_in_stellar_radii_as_transitfit_prints_it():
    """Run C's log: TransitFit's prior for HAT-P-26 b has a mean of 11.735 for a = 0.04748 AU and host_r = 0.87."""
    from pandas import DataFrame
    from firefly.prior.builder import a_in_stellar_radii
    table = DataFrame({'Parameter': ['P', 'a', 'host_r'], 'Input A': [4.23452, 0.04748, 0.87]})
    assert a_in_stellar_radii(table) == 'a = 0.04748 AU is a/R* = 11.74 for a host radius of 0.87 solar radii.'
    assert abs(float(a_in_stellar_radii(table).split('a/R* = ')[1].split()[0]) - 11.735) < 0.01
    assert a_in_stellar_radii(table.iloc[:2]) == '' and a_in_stellar_radii(DataFrame()) == ''
    assert a_in_stellar_radii(table.assign(**{'Input A': ['x', 'y', 'z']})) == ''


def test_the_curve_table_lists_each_filter_once_and_stays_narrow():
    from firefly.console import curve_table
    lines = curve_table([('TESS', 3, 2016), ('JWST NIRISS/SOSS CLEAR;GR700XD', 1, 3200),
                         ('External z (700-800 nm) with a very long label that would wrap', 2, 885)])
    assert lines[0] == 'Light curves: 6 in 3 filters.'
    assert len(lines) == 4 and all(len(l) < 80 for l in lines)
    assert lines[1].split() == ['TESS', '3', 'curves', '2016', 'points']
    assert lines[2].split()[-4:] == ['1', 'curve', '3200', 'points']
    assert '~' in lines[3] and lines[3].split()[-4:] == ['2', 'curves', '885', 'points']


def test_the_fit_plan_names_curves_filters_nlive_and_processes_but_not_batches():
    from types import SimpleNamespace
    from firefly.retrieval import Retrieval
    curves = SimpleNamespace(curves=[('a', 0), ('b', 0), ('c', 1)], __len__=lambda s: 3)
    class C(SimpleNamespace):
        def __len__(self):
            return len(self.curves)
    line = Retrieval.fit_plan(SimpleNamespace(config=SimpleNamespace(nlive=800, nprocs=8)), C(curves=curves.curves))
    assert line == 'Passing 3 curves in 2 filters to TransitFit: nlive 800, 8 processes.'
    one = Retrieval.fit_plan(SimpleNamespace(config=SimpleNamespace(nlive=50, nprocs=1)), C(curves=[('a', 0)]))
    assert one == 'Passing 1 curve in 1 filter to TransitFit: nlive 50, 1 process.'
    assert 'batch' not in line


# ---- TransitFit's printing, condensed -----------------------------------------------------------------

REAL_BLOCK = '''Filter 1 of 9
Initialising LDTK. If stuck here, please check the cache path
This may take some time as we may need to download files...
If this does not work, please try running the code again without coupled mode.

Need to download 240 files, approximately 163.44 MB

Downloading complete.
Running batch 1 of 1
Priors:
Limb darkening model: quadratic
n telescopes: 1
n filters: 1
n epochs: 3
P:	t -	f -	e -	Gaussian - mean: 4.2345 - stdev: 1.1e-05
a:	t -	f -	e -	Gaussian - mean: 11.7 - stdev: 2.3
Total 21 fitting parameters
Running dynesty on 8 cores for this batch.
'''


def _through(text, tmp_path, pieces=1):
    import io
    from firefly.console import TransitFitOutput
    target = io.StringIO()
    out = TransitFitOutput(target, str(tmp_path / 'priors.txt'))
    step = max(1, len(text) // pieces)
    for i in range(0, len(text), step):        # also writes that split lines, as print() does
        out.write(text[i:i + step])
    out.close()
    return target.getvalue()


def test_transitfit_boilerplate_and_priors_blocks_are_condensed_and_kept_in_a_file(tmp_path):
    shown = _through(REAL_BLOCK, tmp_path)
    lines = shown.splitlines()
    assert lines[:6] == ['Filter 1 of 9', '', 'Need to download 240 files, approximately 163.44 MB', '',
                         'Running batch 1 of 1', '  21 fitting parameters, 3 epochs.']
    assert lines[6].startswith("The messages from TransitFit (1 line) are saved in ") and lines[6].endswith('transitfit.log.') and len(lines) == 7
    assert (tmp_path / 'transitfit.log').read_text() == 'Running dynesty on 8 cores for this batch.\n'
    kept = (tmp_path / 'priors.txt').read_text()
    assert kept.startswith('Priors:') and 'stdev: 2.3' in kept and 'Total 21 fitting parameters' in kept


def test_the_filter_gives_the_same_result_however_the_text_is_cut_into_writes(tmp_path):
    whole = _through(REAL_BLOCK, tmp_path)
    for pieces in (2, 7, 40, len(REAL_BLOCK)):
        (tmp_path / 'priors.txt').unlink(missing_ok=True)
        assert _through(REAL_BLOCK, tmp_path, pieces) == whole


def test_other_messages_and_an_unfinished_block_are_passed_on_unchanged(tmp_path):
    text = 'A new TransitFit message\nPriors:\nLimb darkening model: quadratic\n'
    assert _through(text, tmp_path) == text


def test_a_line_without_a_newline_is_passed_on_at_flush(tmp_path):
    import io
    from firefly.console import TransitFitOutput
    target = io.StringIO()
    out = TransitFitOutput(target, str(tmp_path / 'p.txt'))
    out.write('waiting for the download')
    out.flush()
    assert target.getvalue() == 'waiting for the download'


def test_stdout_is_restored_even_if_the_block_fails(tmp_path):
    import sys
    original = sys.stdout
    with pytest.raises(RuntimeError):
        with look.transitfit_output(str(tmp_path / 'p.txt')):
            assert sys.stdout is not original
            raise RuntimeError('fit failed')
    assert sys.stdout is original


def test_prior_values_keep_the_digits_that_matter():
    from firefly.prior.builder import prior_value
    assert prior_value(2455304.6521) == '2455304.6521'     # 6 digits would give 2.4553e+06 or the day
    assert prior_value(0.0371667071745) == '0.037166707'
    assert prior_value(4.234502) == '4.234502' and prior_value(147.312) == '147.312'
    assert prior_value('') == '' and prior_value(None) == '' and prior_value(float('nan')) == ''
    assert prior_value('gaussian') == 'gaussian'


def test_a_new_process_does_not_print_the_dynesty_warning_inside_the_block_and_does_outside_it():
    """TransitFit's batch workers are spawned: they get the environment, not the parent's warning filters."""
    import subprocess
    import sys
    code = ("import warnings; warnings.warn('Specifying slice option while using rwalk sampler or walks option "
            "with a slice sampler does nothing', UserWarning); warnings.warn('another warning', UserWarning)")

    def child():
        return subprocess.run([sys.executable, '-c', code], capture_output=True, text=True).stderr
    outside = child()
    assert 'Specifying slice option' in outside and 'another warning' in outside
    with look.quiet_known_warnings():
        inside = child()
    assert 'Specifying slice option' not in inside and 'another warning' in inside     # only that one
    assert 'PYTHONWARNINGS' not in os.environ or 'Specifying slice' not in os.environ['PYTHONWARNINGS']


def test_an_existing_pythonwarnings_is_kept_and_restored(monkeypatch):
    monkeypatch.setenv('PYTHONWARNINGS', 'default::DeprecationWarning')
    with look.quiet_known_warnings():
        assert os.environ['PYTHONWARNINGS'].startswith('default::DeprecationWarning,ignore:Specifying slice')
    assert os.environ['PYTHONWARNINGS'] == 'default::DeprecationWarning'


def test_the_quality_mask_line_totals_the_files_and_names_the_extremes():
    from firefly.console import quality_mask_line, sector_of
    line = quality_mask_line([('sector 5', 2, 827, 20105), ('sector 6', 0, 541, 18312), ('sector 9', 3, 2703, 20085)], 'default')
    assert line == ("Quality mask 'default': removed 5 of the 54431 cadences with a flux in 3 files. The other 4071 of 58502 (7.0%) were already left "
                    "empty by the pipeline of the mission (from 3.0% in sector 6 to 13.5% in sector 9).")
    assert quality_mask_line([('sector 5', 4, 827, 20105)], 'hard') == \
        "Quality mask 'hard': removed 4 of the 19278 cadences with a flux in 1 file. The other 827 of 20105 (4.1%) were already left empty by the pipeline of the mission."
    assert sector_of('tess2022085151738-s0050-0000000420779000-0222-s') == 'sector 50'
    assert sector_of('/x/mastDownload/tess2019-s0009-000-0120-s/a.csv') == 'sector 9' and sector_of('curve0.csv') is None


def test_progress_rewrites_one_line_on_a_terminal_and_is_silent_off_it(terminal, monkeypatch):
    texts = []
    real = look.console.status
    monkeypatch.setattr(look.console, 'status', lambda *a, **k: texts.append(a[0]) or real(*a, **k))
    with look.progress('Reading the TESS light curves') as tick:
        tick('1 of 3, sector 5: 827 of 20105 cadences masked')
        assert look._waiting == ['Reading the TESS light curves']
    assert look._waiting == [] and len(texts) == 1


def test_progress_does_nothing_off_a_terminal(monkeypatch, capsys):
    monkeypatch.setenv('FIREFLY_PLAIN', '1')
    with look.progress('x') as tick:
        tick('anything')
    assert capsys.readouterr().out == '' and look._waiting == []


def test_progress_inside_a_spinner_is_one_display_and_releases_on_error(terminal):
    with look.waiting('outer'):
        with look.progress('inner') as tick:
            tick('text')
            assert look._waiting == ['outer']
    with pytest.raises(RuntimeError):
        with look.progress('failing'):
            raise RuntimeError('x')
    assert look._waiting == []


def test_transitfit_figures_do_not_warn_inside_the_block_and_are_closed_after_it():
    """TransitFit's plotting.py never closes a figure: 25 of them gave matplotlib's 'More than 20 figures' warning."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.close('all')
    before = matplotlib.rcParams['figure.max_open_warning']
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        with look.transitfit_figures():
            for _ in range(25):
                plt.subplots()
            assert len(plt.get_fignums()) == 25
    assert [w for w in caught if 'figures have been opened' in str(w.message)] == []
    assert plt.get_fignums() == [] and matplotlib.rcParams['figure.max_open_warning'] == before
    with warnings.catch_warnings(record=True) as caught:        # the control: without the block it does warn
        warnings.simplefilter('always')
        for _ in range(22):
            plt.subplots()
    assert any('figures have been opened' in str(w.message) for w in caught)
    plt.close('all')


def test_quick_plots_close_every_figure_they_make(tmp_path, monkeypatch):
    """Firefly's quick_plots() calls TransitFit's quick_plot for every curve, and quick_plot never closes its
    figure: 25 curves (a multi-sector TESS run) gave 'More than 20 figures have been opened'."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from types import SimpleNamespace
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    plt.close('all')
    paths = []
    for i in range(25):
        path = tmp_path / f'c{i}.csv'
        pd.DataFrame({'Time': np.linspace(0, 1, 20), 'Flux': 1.0, 'Flux_err': 1e-3}).to_csv(path, index=False)
        paths.append(str(path))
    curves = SimpleNamespace(paths=paths, __len__=lambda s: 25)

    class C(SimpleNamespace):
        def __len__(self):
            return 25
    run = SimpleNamespace(exo_folder='run')
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        Retrieval.quick_plots(run, C(paths=paths))
    assert [w for w in caught if 'figures have been opened' in str(w.message)] == []
    assert plt.get_fignums() == [] and len(list((tmp_path / 'run' / 'quick_plots').glob('*.png'))) == 25


def test_a_download_progress_bar_is_not_drawn_inside_the_spinner_and_everything_is_restored(terminal):
    """astropy draws its bar whenever sys.stdout.isatty(); inside the spinner that is rich's proxy of the terminal."""
    import sys
    seen = {}
    before = sys.stdout
    with look.progress('Reading the TESS light curves'):
        with look.quiet_progress_bars():
            seen['stdout_is_tty'] = sys.stdout.isatty()
            seen['spinner_target_is_tty'] = look.console.file.isatty()
            seen['spinner_target'] = look.console.file
    assert seen['stdout_is_tty'] is False                       # astropy: no bar
    assert seen['spinner_target'] is terminal                   # rich still writes to the terminal
    assert sys.stdout is before and look.console.file is terminal


def test_the_progress_bars_block_does_nothing_off_a_terminal(pipe):
    import sys
    before = sys.stdout
    with look.quiet_progress_bars():
        assert sys.stdout is before
    assert sys.stdout is before


def test_an_error_inside_the_block_restores_stdout(terminal):
    import sys
    before = sys.stdout
    with pytest.raises(RuntimeError):
        with look.quiet_progress_bars():
            raise RuntimeError('download failed')
    assert sys.stdout is before


def test_the_rule_with_the_planet_comes_before_the_line_that_says_how_it_was_matched(terminal, monkeypatch):
    """'---- WASP 43 b ----' first, then 'Target: WASP-43 b, the closest match to ...' under it."""
    import firefly.prior.archive as archive
    import firefly.auto_retrieval as auto
    from types import SimpleNamespace
    ratios = [('WASP-43 b', 88), ('WASP-3 b', 80)]
    monkeypatch.setattr(archive, 'catalog', SimpleNamespace(load=lambda: None, search=lambda name: (ratios[0], ratios)))
    printed = []
    monkeypatch.setattr(auto, 'say', lambda text='': printed.append(('line', text)))
    real_stage = auto.stage
    monkeypatch.setattr(auto, 'stage', lambda title: (printed.append(('rule', title)), real_stage(title)))
    assert auto._auto_input_check('wasp43b', 1) == 'WASP-43 b'
    assert [kind for kind, _ in printed] == ['rule', 'line'] and printed[0][1] == 'WASP-43 b'
    assert printed[1][1].startswith("Target: WASP-43 b, the closest match to 'wasp43b'")


# ---- LDTk: the spinner instead of its lines and bars ---------------------------------------------------

LDTK_SEQUENCE = '''Initialising LDTK. If stuck here, please check the cache path
This may take some time as we may need to download files...
If this does not work, please try running the code again without coupled mode.

Need to download 240 files, approximately 163.44 MB

Downloading complete.
Running batch 1 of 1
'''


class _Tty(io.StringIO):
    def isatty(self):
        return True


def _through_ldtk(tmp_path, text):
    from firefly.console import TransitFitOutput
    target = _Tty()
    out = TransitFitOutput(target, str(tmp_path / 'p.txt'))
    for i in range(0, len(text), 11):
        out.write(text[i:i + 11])
    return out, target


def test_on_a_terminal_ldtk_is_one_spinner_and_one_summary_line(terminal, tmp_path):
    out, target = _through_ldtk(tmp_path, LDTK_SEQUENCE)
    out.close()
    plain = re.sub(r'\x1b\[[0-9;?]*[A-Za-z]', '', target.getvalue()).replace('\r', '\n')
    lines = [l.strip() for l in plain.split('\n') if l.strip()]
    assert 'Limb darkening (LDTk): downloaded 240 files (163 MB).' in lines
    assert not any('Need to download' in l or 'Initialising LDTK' in l or 'may take some time' in l for l in lines)
    assert lines[-1] == 'Running batch 1 of 1'
    assert lines.index('Limb darkening (LDTk): downloaded 240 files (163 MB).') == len(lines) - 2    # then the next line
    assert any('Limb darkening (LDTk): setting up the filters' in l for l in lines)                  # the spinner text
    assert look._waiting == []


def test_off_a_terminal_ldtk_keeps_only_the_size_line(pipe, tmp_path):
    out, target = _through_ldtk(tmp_path, LDTK_SEQUENCE)
    out.close()
    assert target.getvalue().splitlines() == ['', 'Need to download 240 files, approximately 163.44 MB', '',
                                              'Running batch 1 of 1']
    assert 'Limb darkening' not in target.getvalue() and 'Initialising' not in target.getvalue()
    assert look._waiting == []


def test_an_unfinished_ldtk_spinner_is_stopped_when_the_fit_ends_or_fails(terminal, tmp_path):
    out, target = _through_ldtk(tmp_path, 'Initialising LDTK. If stuck here, please check the cache path\n')
    assert look._waiting == ['LDTk']
    out.close()
    assert look._waiting == []
    with pytest.raises(RuntimeError):
        with look.transitfit_output(str(tmp_path / 'q.txt')):
            import sys
            sys.stdout.write('Initialising LDTK. If stuck here, please check the cache path\n')
            raise RuntimeError('fit failed')
    assert look._waiting == []


def test_ldtks_own_progress_bars_are_silenced_inside_the_block_and_restored_after(capsys):
    import ldtk.client as client
    kept = client.tqdm
    with look.quiet_ldtk_bars():
        assert list(client.tqdm(range(3), desc='Updating server file list')) == [0, 1, 2]
        with client.tqdm(desc='LDTk downloading uncached files', total=2) as bar:
            bar.update(1)
    captured = capsys.readouterr()
    assert captured.err == '' and captured.out == ''
    assert client.tqdm is kept


def test_the_spinner_goes_on_through_the_silent_profile_building_and_blank_lines_are_swallowed(terminal, tmp_path):
    """After 'Downloading complete.' LDTk builds its profiles and prints nothing: the spinner must not stop there."""
    out, target = _through_ldtk(tmp_path, LDTK_SEQUENCE.replace('Running batch 1 of 1\n', ''))
    assert look._waiting == ['LDTk'] and out.ldtk.live is not None          # still running, no line of ours yet
    shown = re.sub(r'\x1b\[[0-9;?]*[A-Za-z]', '', target.getvalue())
    assert 'Need to download' not in shown and shown.count('\n\n') == 0   # the blank lines did not pass
    out.write('Priors:\nn epochs: 3\nTotal 21 fitting parameters\n')        # the next real output ends it
    assert look._waiting == [] and out.ldtk.live is None
    assert 'Limb darkening (LDTk): downloaded 240 files (163 MB).' in target.getvalue()
    out.close()


# ---- tqdm bars replaced by the firefly spinner --------------------------------------------------------

DYNESTY_POSTFIX = 'bound: 253 | nc: 47 | ncall: 2105272 | eff(%):  1.922 | loglstar: 12064.821 | logz: 12009.133 | dlogz: 651.146 >  0.809'


def test_the_sampler_line_says_progress_time_and_what_dynesty_reports():
    from firefly.console import sampler_text
    line = sampler_text(40473, 64012, 635, DYNESTY_POSTFIX)
    assert line == 'Sampling 63% · 40,473 it · 10:35 elapsed · 6:09 left · dlogz 651 → 0.81'
    assert len(line) + 6 <= 80                    # the spinner and the line fit an 80 column terminal
    # early on dynesty's own estimate of the total is meaningless (132 million iterations): no percent, no ETA
    early = sampler_text(223, 132241939, 2, DYNESTY_POSTFIX)
    assert early.startswith('Sampling · 223 iterations · 0:02 elapsed') and '%' not in early and 'left' not in early
    assert sampler_text(10, None, 1, '') == 'Sampling · 10 iterations · 0:01 elapsed'
    assert look.clock(73) == '1:13' and look.clock(4000) == '1:06:40'


def test_a_bar_on_a_terminal_is_one_spinner_line_and_leaves_one_summary_line(terminal, capsys, monkeypatch):
    target = _Tty()
    monkeypatch.setattr(look, '_terminals', [target])
    monkeypatch.setattr(look, '_main', [os.getpid()])
    bar = look.FireflyBar(initial=0)
    assert bar.live is not None and look._waiting == ['bar']
    bar.set_postfix_str(DYNESTY_POSTFIX, refresh=False)
    bar.update(1200 - bar.n)
    bar.close()
    bar.close()                                           # closing twice is harmless
    assert look._waiting == []
    assert 'Sampling · 1,200 iterations' in target.getvalue()                       # the spinner text
    out = capsys.readouterr().out
    assert out.count('Sampling done: 1,200 iterations in 0:00, logz 12009.133.') == 1


def test_a_bar_off_a_terminal_draws_nothing_and_leaves_the_one_line(pipe, capsys, monkeypatch):
    monkeypatch.setattr(look, '_terminals', [io.StringIO()])
    monkeypatch.setattr(look, '_main', [os.getpid()])
    bar = look.FireflyBar()
    for i in range(1, 2001):
        bar.update(1)
        bar.set_postfix_str(f'logz: {-i}.5 | dlogz: 9 > 0.8', refresh=False)
    bar.close()
    assert bar.live is None
    assert capsys.readouterr().out == 'Sampling done: 2,000 iterations in 0:00, logz -2000.5.\n'


def test_a_worker_process_never_draws_or_prints(terminal, capsys, monkeypatch):
    """A forked worker has the patched module too: it must not draw over the parent's line."""
    monkeypatch.setattr(look, '_terminals', [_Tty()])
    monkeypatch.setattr(look, '_main', [os.getpid() + 1])
    bar = look.FireflyBar()
    bar.update(900)
    bar.close()
    assert bar.live is None and capsys.readouterr().out == '' and look._waiting == []


def test_dynesty_gets_the_firefly_bar_inside_the_fit_and_the_workers_are_silenced(tmp_path):
    import dynesty.utils as du
    real = du.tqdm
    before = os.environ.get('TQDM_DISABLE')
    with look.transitfit_output(str(tmp_path / 'p.txt')):
        pbar, _ = du.get_print_func(None, True)
        assert type(pbar) is look.FireflyBar
        assert os.environ['TQDM_DISABLE'] == '1'            # inherited by the workers TransitFit starts
        pbar.close()
    assert du.tqdm is real and os.environ.get('TQDM_DISABLE') == before


def test_a_real_nested_sampler_runs_with_the_firefly_bar(tmp_path, capsys):
    """The methods dynesty really calls on its bar: this runs the sampler, not a copy of its interface."""
    import dynesty
    import numpy as np
    with look.transitfit_output(str(tmp_path / 'p.txt')):
        sampler = dynesty.NestedSampler(lambda x: -0.5 * np.sum(x ** 2), lambda u: 10 * u - 5, 2, nlive=60,
                                        rstate=np.random.default_rng(1))
        sampler.run_nested(dlogz=1.0, print_progress=True)
    out = capsys.readouterr().out
    assert out.count('Sampling done:') == 1 and 'it/s' not in out and '|' not in out.replace('Sampling done', '')


def test_the_scrambled_output_warning_becomes_a_statement_of_what_is_shown(tmp_path):
    from firefly.console import TransitFitOutput
    target = io.StringIO()
    out = TransitFitOutput(target, str(tmp_path / 'p.txt'))
    out.write('TransitFit is spawning n_procs = 2 processes. Dynesty output might look scrambled!\n')
    out.close()
    assert target.getvalue() == 'Sampling the batches using 2 processes (the progress of each is not shown).\n'


# ---- the pinned status line (ADR 0019) -----------------------------------------------------------------

@pytest.fixture
def pinned_run(terminal, monkeypatch):
    """A terminal console and a fresh pinned status, so a test cannot leave one running."""
    monkeypatch.setattr(look, 'pinned', look.PinnedStatus())
    yield look.pinned
    look.pinned.stop()


def test_a_run_has_exactly_one_live_display_and_everything_else_goes_above_it(pinned_run, terminal, monkeypatch):
    import sys
    from rich.live import Live
    starts = []
    real_start = Live.start
    monkeypatch.setattr(Live, 'start', lambda self, *a, **k: (starts.append(1), real_start(self, *a, **k))[1])
    before = sys.stdout
    with look.pinned_status() as pinned:
        assert pinned.running and sys.stdout is not before          # rich's proxy
        look.stage('Fitting')
        look.say('Passing 3 curves in 2 filters to TransitFit')
        print('a plain print')
        with look.waiting('Asking MAST'):
            with look.progress('Reading the TESS light curves') as tick:
                tick('1 of 4, sector 5: downloading')
                bar = look.FireflyBar()                                   # the sampler's bar
                monkeypatch.setattr(look, '_main', [os.getpid()])
                ldtk = look.LdtkSpinner(terminal)
                assert ldtk.start('Limb darkening (LDTk): setting up the filters')
                assert pinned.text().startswith('Limb darkening')          # the latest task is the line
                ldtk.stop()
                assert pinned.text().startswith('Reading the TESS light curves: 1 of 4')
                bar.close()
        assert pinned.text() == 'Fitting'                                  # no task: the stage
    assert sum(starts) == 1
    assert sys.stdout is before and not pinned.running
    text = terminal.getvalue()
    assert text.index('Fitting ─') < text.index('Passing 3 curves') < text.index('a plain print')


def test_the_pinned_line_is_stopped_and_the_streams_restored_when_the_run_fails(pinned_run):
    import sys
    out, err = sys.stdout, sys.stderr
    with pytest.raises(KeyboardInterrupt):
        with look.pinned_status():
            raise KeyboardInterrupt
    assert sys.stdout is out and sys.stderr is err and not look.pinned.running


def test_the_line_is_stopped_for_a_prompt_and_comes_back_with_its_tasks(pinned_run):
    import sys
    with look.pinned_status() as pinned:
        look.stage('Priors')
        with look.progress('Reading') as tick:
            tick('2 of 3')
            during = sys.stdout
            with look.pinned_paused():
                assert not pinned.running and sys.stdout is not during       # the real stdout: input() works
                assert pinned.stack == [['Reading: 2 of 3']]                  # the tasks wait for it
            assert pinned.running and pinned.stage_title == 'Priors'
            assert pinned.text() == 'Reading: 2 of 3'


def test_a_sampler_bar_leaves_console_file_pointing_at_the_terminal(pinned_run, terminal, tmp_path):
    """If console.file resolved to the output filter, the redraws would go into its line buffer and the line would freeze."""
    with look.pinned_status():
        with look.transitfit_output(str(tmp_path / 'p.txt')):
            assert look.console.file is terminal


def test_nothing_is_pinned_off_a_terminal(pipe, monkeypatch, capsys):
    monkeypatch.setattr(look, 'pinned', look.PinnedStatus())
    with look.pinned_status() as pinned:
        assert not pinned.running
        with look.waiting('x'), look.progress('y') as tick:
            tick('z')
        look.say('one line')
    assert capsys.readouterr().out == 'one line\n'


def test_a_forked_worker_prints_to_the_real_streams_and_draws_nothing(pinned_run):
    import sys
    with look.pinned_status() as pinned:
        pinned.pid = os.getpid() + 1            # as if this were the child of a fork
        pinned.forked()
        assert pinned.live is None and sys.stdout is pinned.streams[0]
        pinned.pid = os.getpid()


def test_a_real_fork_while_the_line_is_running_neither_hangs_nor_draws(pinned_run):
    """A forked worker took a console that the refresh thread was writing, and hung: the gate is held across the fork."""
    import sys
    with look.pinned_status() as pinned:
        looked_before = sys.stdout
        pid = os.fork()
        if pid == 0:                                   # the worker
            ok = (pinned.live is None and sys.stdout is pinned.streams[0] and not pinned.gate.locked())
            os._exit(0 if ok else 3)
        for _ in range(100):                            # a hang would be the failure: do not wait for ever
            done, status = os.waitpid(pid, os.WNOHANG)
            if done:
                break
            import time
            time.sleep(0.05)
        else:
            os.kill(pid, 9)
            os.waitpid(pid, 0)
            pytest.fail('the forked worker hung')
        assert os.WEXITSTATUS(status) == 0
        assert pinned.running and not pinned.gate.locked() and sys.stdout is looked_before   # the parent is unchanged


def test_a_pool_announced_by_transitfit_is_expected_by_the_watch_and_the_line_is_not_hidden(pinned_run, tmp_path):
    from firefly.console import TransitFitOutput
    from firefly.console.workers import WorkerWatch
    target = io.StringIO()
    with look.pinned_status() as pinned:
        watch = WorkerWatch(str(tmp_path / 'worker_logs'), target, pinned)
        out = TransitFitOutput(target, str(tmp_path / 'p.txt'), watch)
        out.write('TransitFit is spawning n_procs = 2 processes. Dynesty output might look scrambled!\n')
        assert not pinned.hidden and watch._expected == 2                # the workers are quiet: nothing to make room for
        assert 'Sampling the batches using 2 processes. Their output is saved in ' in target.getvalue()
        out.close()



def test_a_hidden_line_draws_nothing(pinned_run):
    from rich.console import Console
    pinned = pinned_run
    line = look._PinnedLine(pinned)
    sink = Console(file=io.StringIO(), force_terminal=True, width=60)
    pinned.stage_title = 'Fitting'
    assert len(list(line.__rich_console__(sink, sink.options))) == 1
    pinned.hidden = True
    assert list(line.__rich_console__(sink, sink.options)) == []
