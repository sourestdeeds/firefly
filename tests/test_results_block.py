"""The Results block (ADR 0038): the fit beside the archive, coloured only where the archive gives an error."""
import io
import json
import os

import pytest
from rich.console import Console

import firefly.console as look
from firefly.console import results_block
from firefly.console.results_block import block, difference, digits, value

FIXTURES = os.path.join(os.path.dirname(__file__), 'fixtures', 'results_block')
# NASA Exoplanet Archive pscomppars, 2026-12: a/R* (pl_ratdor), inclination with its error, Rp/R* (pl_ratror)
ARCHIVE = {
    # what PriorBuilder.archive_values gives from the archive row (checked below against the real `priors()`): a/R* from a and R*,
    # Rp/R* from the radius and R*, the inclination with its error; TrES-2 b from its NASA row by hand (a 0.03568 AU, R* 1.12, 1.36 R_Jup)
    'wasp39b': {'a/R*': (11.056, None), 'inc': (87.32, 0.17), 'Rp/R*': (0.12495, None)},
    'wasp43b': {'a/R*': (5.089, None), 'inc': (82.6, 1.3), 'Rp/R*': (0.15928, None)},
    'tres2b': {'a/R*': (6.850, None), 'inc': (83.57, 0.14), 'Rp/R*': (0.12478, None)},
    'wasp18b': {'a/R*': (3.48, None), 'inc': (83.5, 2.0), 'Rp/R*': (0.1018, None)},
}


def lines(planet, **kw):
    return block(os.path.join(FIXTURES, f'{planet}_summary_output.csv'), ARCHIVE[planet], **kw)


def text(parts):
    return ''.join(t for t, _ in parts)


def test_the_numbers_are_those_of_the_fit_with_two_figures_of_the_error():
    assert value(0.15836, 0.00026) == '0.15836 ± 0.00026' and value(4.82, 0.0216) == '4.820 ± 0.022'
    assert value(82.02, 0.0926, ' °') == '82.020 ± 0.093 °' and value(1.5) == '1.5' and value(0.81347403) == '0.81347403'
    assert value(0.15928216, None, figures=4) == '0.1593' and value(5.0890944, None, figures=4) == '5.089'
    assert digits(0.00026) == 5 and digits(0.022) == 3 and digits(1.3) == 1 and digits(None) == 3


def test_the_wasp43b_block_has_every_row_and_the_values_of_summary_output():
    out = lines('wasp43b')
    rows = [text(p) for p in out]
    assert rows[0].split() == ['fit', 'archive', 'difference']
    names = [r.split()[0] for r in rows[1:-2]]
    assert names == ['Rp/R*', 'a/R*', 'inclination', 'b', 'P']
    assert '0.15836' in rows[1] and '0.15928' in rows[1] and '0.159282' not in rows[1]     # the archive's digits follow the fit's, not a double's
    assert '4.820' in rows[2] and '5.089' in rows[2]
    assert '82.0' in rows[3] and '82.6 ± 1.3' in rows[3]
    assert rows[-2].startswith('σ: ') and rows[-1].startswith('otherwise')


def test_a_difference_is_coloured_only_where_the_archive_gives_an_error():
    out = {text(p).split()[0]: p for p in lines('wasp43b')[1:-2]}
    assert out['Rp/R*'][-1][1] == 'dim' and out['a/R*'][-1][1] == 'dim'          # no archive error: the fit's alone, no colour
    assert out['inclination'][-1][1] == 'good'                                     # 82.02 against 82.6 +- 1.3: well inside 3 sigma
    assert len(out['b']) == 2 and [r for _, r in out['b']] == ['dim', 'bold']      # no archive value: no difference at all


@pytest.mark.parametrize('planet', ['wasp39b', 'wasp43b', 'tres2b', 'wasp18b'])
def test_fits_known_to_be_good_show_no_amber(planet):
    for parts in lines(planet):
        assert all(role != 'warn' for _, role in parts)


def test_amber_when_the_archive_gives_an_error_and_the_two_are_over_3_sigma_apart():
    sigma, role = difference(82.02, 0.09, 85.0, 0.3)
    assert role == 'warn' and sigma == pytest.approx(-9.5, abs=0.1)
    assert difference(82.02, 0.09, 82.2, 0.3)[1] == 'good'
    assert difference(82.02, 0.09, 85.0, None)[1] == 'dim'                          # over 3 sigma of the fit's error, and no colour
    assert difference(82.02, None, 85.0, 0.3) == (None, 'dim')
    out = {text(p).split()[0]: p for p in block(os.path.join(FIXTURES, 'wasp43b_summary_output.csv'), {'inc': (85.0, 0.3)})[1:-2]}
    assert out['inclination'][-1][1] == 'warn' and '−' in out['inclination'][-1][0]


def test_a_value_the_archive_lacks_has_no_comparison_and_the_block_still_prints():
    out = block(os.path.join(FIXTURES, 'wasp43b_summary_output.csv'), {})
    rows = [text(p) for p in out]
    assert len(rows) == 8 and all('σ' not in r for r in rows[1:-2])


def test_several_filters_name_their_rows_and_only_the_tess_band_has_the_archives_rp():
    # the same summary read as if it were two filters of a joint fit: only filter 0 exists, labelled TESS
    out = [text(p) for p in lines('wasp43b', labels=('TESS', 'JWST NIRISS'))]
    assert out[1].startswith('Rp/R* (TESS)') and '0.15928' in out[1]


def test_a_long_filter_name_never_runs_into_its_value(tmp_path):
    # the joint fit of WASP-39 b of 2026-12-24, whose block had "GR700XD)0.14499"
    path = tmp_path / 'summary_output.csv'
    path.write_text('Parameter,Filter,Best,Error\nrp/r*,0,0.14305,0.00045\nrp/r*,1,0.14499,0.0002\nrp/r*,2,0.1450,0.0002\na/r*,-,11.43,0.03\ninc,-,87.8,0.05\n')
    names = ('TESS', 'JWST NIRISS/SOSS CLEAR;GR700XD', 'HST WFC3 G141')
    out = [text(p) for p in block(str(path), {'a/R*': (11.39, 0.1)}, labels=names)]
    assert out[2] == 'Rp/R* (JWST NIRISS/SOSS CLEAR;GR700XD)' and out[3].strip().startswith('0.14499 ')          # a line of its own, and the value under it
    starts = {r.index(v) for r, v in ((out[0], 'fit '), (out[1], '0.14305'), (out[3], '0.14499'), (out[4], '0.1450'), (out[5], '11.43'))}
    assert len(starts) == 1 and out[4].startswith('Rp/R* (HST WFC3 G141) ') and all(len(r) < 80 for r in out[:-2])
    assert text(block(str(path), {}, labels=('TESS', 'x', 'y'))[0]).index('fit') == 16


def test_the_lines_are_narrow_enough_for_a_terminal():
    assert all(len(text(p)) <= 100 for p in lines('wasp43b'))


def test_on_a_terminal_the_parts_are_coloured_and_off_one_the_text_is_plain(monkeypatch, capsys):
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=True, width=120, color_system='standard'))
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.delenv('FIREFLY_PLAIN', raising=False)
    parts = lines('wasp43b')[3]
    look.say_parts(parts)
    assert '\x1b[32m' in out.getvalue() and '[x]' not in out.getvalue()               # the green difference of the inclination
    monkeypatch.setenv('FIREFLY_PLAIN', '1')
    look.say_parts(parts)
    assert capsys.readouterr().out == text(parts) + '\n'


def test_a_run_prints_the_block_and_survives_a_missing_file(tmp_path, capsys):
    import types
    from firefly.retrieval import Retrieval
    run = types.SimpleNamespace(results_folder=str(tmp_path), archive_values=ARCHIVE['wasp43b'], archive_label='NASA')
    Retrieval.show_results(run, ['TESS'])
    assert 'Unable to display the results' in capsys.readouterr().out
    import shutil
    shutil.copy(os.path.join(FIXTURES, 'wasp43b_summary_output.csv'), tmp_path / 'summary_output.csv')
    Retrieval.show_results(run, ['TESS'])
    out = capsys.readouterr().out
    assert 'archive (NASA)' in out and '0.15836 ± 0.00026' in out and '0.15928' in out


def test_the_builder_gives_the_archive_values_the_priors_were_built_from_and_not_derived_ones():
    import numpy as np
    from firefly.prior.builder import PriorBuilder
    b = PriorBuilder.__new__(PriorBuilder)
    b.a, b.rs, b.inc, b.inc_err, b.rp, b.derived, b.inc_source = 0.0142, 0.6, 82.6, 1.3, 0.1594, [], 'archive'
    b.archive = 'nasa'
    got = b.archive_values()
    assert got['a/R*'][0] == pytest.approx(0.0142 * 1.495978707e11 / (0.6 * 6.957e8), rel=1e-6) and got['a/R*'][1] is None
    assert got['inc'] == (82.6, 1.3) and got['Rp/R*'][0] == pytest.approx(0.1594 * 71492000 / (0.6 * 6.957e8))     # a radius in Jupiter radii
    b.archive = 'spearnet'
    assert b.archive_values()['Rp/R*'] == (0.1594, None)                                                          # the SPEARNET column is Rp/R*
    b.archive = 'nasa'
    b.derived, b.inc_source, b.inc_err = ['a = 0.0142 AU from Kepler\'s third law (ADR 0035).'], 'duration', np.nan
    got = b.archive_values()
    assert 'a/R*' not in got and 'inc' not in got and 'Rp/R*' in got                 # derived values are not the archive's
    b.inc_source = 'archive'
    assert b.archive_values()['inc'] == (82.6, None)                                  # no error stated: none claimed


@pytest.fixture
def archives(tmp_path, monkeypatch):
    """The small archive fixtures (real NASA rows of WASP-18 b, WASP-39 b, WASP-43 b ...) as the cache of a fresh folder; nothing downloaded."""
    import shutil
    from firefly.prior import archive
    from firefly.prior.archive import ArchiveCatalog
    monkeypatch.chdir(tmp_path)
    shutil.copytree(os.path.join(os.path.dirname(__file__), 'fixtures', 'archives'), tmp_path / 'firefly_runs/data', copy_function=shutil.copyfile)
    monkeypatch.setattr(archive, 'catalog', ArchiveCatalog())
    monkeypatch.setattr(archive, '_fetch_csv', lambda *a: pytest.fail('tried to download'))
    return tmp_path


@pytest.mark.parametrize('planet, name', [('wasp43b', 'WASP-43 b'), ('wasp39b', 'WASP-39 b'), ('wasp18b', 'WASP-18 b')])
def test_the_real_priors_give_the_archive_values_the_block_compares_with(archives, capsys, planet, name):
    """Through priors() itself, with real NASA rows: the values are those of the row (a/R* from a and R*, Rp/R* from the radius)."""
    import pandas as pd
    from firefly import priors
    row = pd.read_csv(os.path.join(os.path.dirname(__file__), 'fixtures', 'archives', 'nasa.csv.gz')).set_index('pl_name').loc[name]
    repack = priors(name, archive='nasa', user=False)[7]
    got = repack.attrs['archive_values']
    assert got['a/R*'][0] == pytest.approx(row.pl_orbsmax * 1.495978707e11 / (row.st_rad * 6.957e8), rel=1e-6)
    assert got['Rp/R*'][0] == pytest.approx(row.pl_radj * 71492000 / (row.st_rad * 6.957e8), rel=1e-6)
    assert got['inc'] == (pytest.approx(row.pl_orbincl), pytest.approx(row.pl_orbinclerr1))
    assert repack.attrs['archive_name'] == 'NASA'
    assert 0.05 < got['Rp/R*'][0] < 0.3                                   # a ratio, not the 0.93 of a radius in Jupiter radii
    if planet in ('wasp43b', 'wasp39b'):                                  # and the block of the real fit beside it has no amber
        out = block(os.path.join(FIXTURES, f'{planet}_summary_output.csv'), got, archive_name='archive (NASA)')
        assert all(role != 'warn' for parts in out for _, role in parts)
