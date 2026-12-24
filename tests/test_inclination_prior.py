"""
The width of the prior on the inclination (ADR 0026), on real NASA archive rows
(tests/fixtures/nasa_inclination_rows.csv: the 14 scoreboard planets and one with no stated error). No network.
"""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly import priors
from firefly.prior import archive
from firefly.config import FitConfig
from firefly.prior.builder import (INCLINATION_ERRORS, INCLINATION_FLOOR, PriorBuilder, inclination_warning,
                                   inclination_width)

FIX = Path(__file__).parent / 'fixtures'
INC = pd.read_csv(FIX / 'nasa_inclination_rows.csv').set_index('pl_name')
ECC = pd.read_csv(FIX / 'nasa_eccentricity_rows.csv')


def catalog(rows):
    return SimpleNamespace(nasa=rows, eu=rows, org=rows, oec=rows, spearnet=rows,
                           spearnet_uncoupled=rows.iloc[:0], tic=lambda n: 'N/A')


def inclination_row(rows, name, **changes):
    table = rows.copy()
    for key, value in changes.items():
        table.loc[table['pl_name'] == name, key] = value
    return table


def test_width_is_three_errors_or_three_degrees_whichever_is_larger():
    # real archive errors: 0.7 (HAT-P-26 b), 1.3 (WASP-43 b), 2.0 (WASP-18 b), none (Kepler-257 d)
    assert inclination_width(INC.loc['HAT-P-26 b', 'pl_orbinclerr1']) == INCLINATION_FLOOR == 3.
    assert inclination_width(INC.loc['WASP-43 b', 'pl_orbinclerr1']) == pytest.approx(3.9)
    assert inclination_width(INC.loc['WASP-18 b', 'pl_orbinclerr1']) == pytest.approx(6.0)
    assert INCLINATION_ERRORS == 3.
    for missing in (INC.loc['Kepler-257 d', 'pl_orbinclerr1'], None, np.nan, 0, -1, 'x'):
        assert inclination_width(missing) == INCLINATION_FLOOR


def test_the_widths_for_the_scoreboard_planets_are_a_sixth_of_the_old_ones():
    old = INC['pl_orbincl'] * 0.2
    new = INC['pl_orbinclerr1'].map(inclination_width)
    assert (new <= 6.0).all() and (new >= 3.0).all() and (old > 15).all()
    assert (old / new).min() > 2.5 and (old / new).median() > 5


def build(rows, name, **kwargs):
    b = PriorBuilder(name, archive='nasa', catalog=catalog(rows), **kwargs)
    summary = b.build()
    return b, summary.set_index('Parameter').loc['inc']


def test_the_default_is_the_old_width(capsys):
    b, inc = build(ECC, 'HAT-P-26 b')
    assert inc['Distribution'] == 'gaussian' and inc['Input B'] == pytest.approx(inc['Input A'] * 0.2)
    b.report(b.summary())
    assert 'Inclination prior width' not in capsys.readouterr().out


@pytest.mark.parametrize('error, width', [(0.7, 3.0), (2.0, 6.0)])
def test_the_scatter_width_reaches_the_priors(error, width):
    rows = inclination_row(ECC, 'HAT-P-26 b', pl_orbinclerr1=error)
    b, inc = build(rows, 'HAT-P-26 b', inclination_prior='scatter')
    assert inc['Input A'] == pytest.approx(88.6) and inc['Input B'] == pytest.approx(width)


def test_the_report_says_where_the_width_came_from(capsys):
    def report(error):
        rows = inclination_row(ECC, 'HAT-P-26 b', pl_orbinclerr1=error)
        b = PriorBuilder('HAT-P-26 b', archive='nasa', catalog=catalog(rows), inclination_prior='scatter')
        b.build()
        b.report(b.summary())
        return capsys.readouterr().out
    assert 'the minimum of 3 degrees, as the archive gives no error' in report(np.nan)
    assert 'the minimum of 3 degrees, as 3 times the archive error of 0.7 is less than this' in report(0.7)
    out = report(2.0)
    assert 'Prior on the inclination with a width of 6.00 degrees: 3 times the archive error of 2.' in out and 'the minimum of' not in out


def test_an_unknown_inclination_prior_is_refused_before_any_work():
    with pytest.raises(ValueError, match="inclination_prior must be 'wide' or 'scatter'"):
        PriorBuilder('HAT-P-26 b', archive='nasa', catalog=catalog(ECC), inclination_prior='narrow')
    with pytest.raises(ValueError, match="inclination_prior"):
        FitConfig(inclination_prior='narrow').resolve()
    assert FitConfig().inclination_prior == 'wide'


def test_priors_called_by_hand_keeps_the_old_width(monkeypatch):
    monkeypatch.setattr(archive, 'catalog', catalog(ECC))
    inc = priors('HAT-P-26 b', archive='nasa', user=False)[7].set_index('Parameter').loc['inc']
    assert inc['Input B'] == pytest.approx(88.6 * 0.2)
    inc = priors('HAT-P-26 b', archive='nasa', user=False,
                 inclination_prior='scatter')[7].set_index('Parameter').loc['inc']
    assert inc['Input B'] == pytest.approx(3.0)


def test_the_warning_for_a_fit_that_ends_far_from_the_prior():
    assert inclination_warning(88.6, 88.6, 3.0) is None
    assert inclination_warning(94.0, 88.6, 3.0) is None                  # 1.8 widths
    note = inclination_warning(82.0, 88.6, 3.0)                          # 2.2 widths
    assert note and '2.2 prior widths' in note and 'too narrow' in note
    assert inclination_warning(np.nan, 88.6, 3.0) is None and inclination_warning(80., 88.6, 0.) is None


def run_check(tmp_path, prior_mode, fitted, capsys):
    from firefly.retrieval import Retrieval
    pd.DataFrame([['inc', 'gaussian', 88.6, 3.0, '']], columns=['Parameter', 'Distribution', 'Input_A', 'Input_B',
                                                              'Filter']).to_csv(tmp_path / 'priors.csv', index=False)
    (tmp_path / 'out').mkdir(exist_ok=True)
    pd.DataFrame({'Parameter': ['inc'], 'Best': [fitted]}).to_csv(tmp_path / 'out' / 'Complete_results.csv', index=False)
    fake = SimpleNamespace(config=SimpleNamespace(inclination_prior=prior_mode, a_prior_width=0.2, ephemeris_source='auto'), priors_csv=str(tmp_path / 'priors.csv'),
                           results_folder=str(tmp_path / 'out'))
    note = Retrieval.check_inclination(fake)
    return note, capsys.readouterr().out


def test_the_run_reports_a_fit_far_from_a_scatter_prior_and_only_then(tmp_path, capsys):
    note, out = run_check(tmp_path, 'scatter', 81.0, capsys)
    assert note and 'too narrow' in out
    assert run_check(tmp_path, 'scatter', 88.0, capsys)[0] is None
    assert run_check(tmp_path, 'wide', 81.0, capsys) == (None, '')                # nothing said for the old prior
    (tmp_path / 'out' / 'Complete_results.csv').unlink()
    assert run_check.__name__ and Retrieval_check_never_raises(tmp_path)


def Retrieval_check_never_raises(tmp_path):
    from firefly.retrieval import Retrieval
    fake = SimpleNamespace(config=SimpleNamespace(inclination_prior='scatter', a_prior_width=0.2, ephemeris_source='auto'), priors_csv=str(tmp_path / 'none.csv'),
                           results_folder=str(tmp_path / 'none'))
    return Retrieval.check_inclination(fake) is None



def test_the_run_passes_the_setting_to_the_priors(monkeypatch):
    from firefly import retrieval
    from firefly.retrieval import Retrieval
    seen = {}

    def fake_priors(exoplanet, **kwargs):
        seen.update(kwargs)
        return ((5000, 1), (0, 1), (1, 1), (4.5, 1), 2450000., 3., 120., 'table')

    monkeypatch.setattr(retrieval, 'priors', fake_priors)
    fake = SimpleNamespace(exoplanet='X b', config=SimpleNamespace(edit_priors=False, fit_ttv=False, inclination_prior='scatter', a_prior_width=0.2, ephemeris_source='auto'))
    assert Retrieval.load_priors(fake, 'nasa', False) == 'table'
    assert seen['inclination_prior'] == 'scatter' and seen['fit_eccentricity'] is False


# --- the width of the prior on a (ADR 0026, second reading) --------------------------------------------

@pytest.mark.parametrize('fraction', [0.05, 0.1, 0.2])
def test_the_width_of_the_a_prior_is_a_fraction_of_a(fraction, capsys):
    b = PriorBuilder('HAT-P-26 b', archive='nasa', catalog=catalog(ECC), a_prior_width=fraction)
    summary = b.build().set_index('Parameter').loc['a']
    assert summary['Input B'] == pytest.approx(summary['Input A'] * fraction)
    b.report(b.summary())
    out = capsys.readouterr().out
    assert ('about' in out and 'density of the star' in out) == (fraction != 0.2)
    assert ('about %.0f%% in the density of the star' % (300 * fraction) in out) == (fraction != 0.2)


@pytest.mark.parametrize('bad', [0, -0.1, 1.5, None, 'wide'])
def test_a_bad_a_width_is_refused(bad):
    with pytest.raises(ValueError, match='a_prior_width'):
        PriorBuilder('HAT-P-26 b', archive='nasa', catalog=catalog(ECC), a_prior_width=bad)
    with pytest.raises(ValueError, match='a_prior_width'):
        FitConfig(a_prior_width=bad).resolve()


def test_the_a_width_reaches_priors_by_hand_and_the_run(monkeypatch):
    from firefly import retrieval
    from firefly.retrieval import Retrieval
    monkeypatch.setattr(archive, 'catalog', catalog(ECC))
    a = priors('HAT-P-26 b', archive='nasa', user=False, a_prior_width=0.05)[7].set_index('Parameter').loc['a']
    assert a['Input B'] == pytest.approx(a['Input A'] * 0.05)
    assert FitConfig().a_prior_width == 0.2
    seen = {}
    monkeypatch.setattr(retrieval, 'priors', lambda exoplanet, **kw: seen.update(kw) or ((5000, 1), (0, 1), (1, 1), (4.5, 1), 2450000., 3., 120., 'table'))
    fake = SimpleNamespace(exoplanet='X b', config=SimpleNamespace(edit_priors=False, fit_ttv=False, inclination_prior='wide', a_prior_width=0.1, ephemeris_source='auto'))
    Retrieval.load_priors(fake, 'nasa', False)
    assert seen['a_prior_width'] == 0.1
