"""
Repairs from the third round of the code review of main (2026-12-16); each test fails on the code before.
"""
import numpy as np
import pandas as pd
import pytest
from astropy.table import Table
from pathlib import Path
from types import SimpleNamespace

from firefly.missions.tess import BITMASKS, TessMission
from firefly.prior.builder import PriorBuilder

ROWS = pd.read_csv(Path(__file__).parent / 'fixtures' / 'nasa_eccentricity_rows.csv')
SIGNIFICANT = 'HAT-P-17 b'          # e 0.35 +- 0.01, omega 201


# --- the TESS quality mask is a bit mask ----------------------------------------------------------------------------

def tess_table(quality):
    n = len(quality)
    return Table({'TIME': np.arange(n, dtype=float), 'PDCSAP_FLUX': np.ones(n), 'PDCSAP_FLUX_ERR': np.full(n, 1e-3),
                  'QUALITY': np.asarray(quality, dtype=np.int32)})


@pytest.mark.parametrize('bitmask', ['default', 'hard'])
def test_a_cadence_with_several_flags_is_masked_if_any_of_them_is_in_the_mask(tmp_path, monkeypatch, bitmask):
    """SPOC combines flags as bits (36 = 4 + 32, 16512 = 16384 + 128): the mask removes a cadence if any bit is in it."""
    monkeypatch.chdir(tmp_path)
    quality = [0, 4, 36, 148, 16512, 1024, 65536]            # 1024 and 65536 are not in either mask
    mission = TessMission('X b', 'run', bitmask=bitmask)      # relative, as the pipeline gives it
    csv = mission._save(tess_table(quality), 'tess-x')
    kept = pd.read_csv(csv)
    assert len(kept) == 3                                      # 0, 1024 and 65536
    assert mission.masked == [(mission.masked[0][0], 4, 0, 7)]
    assert set(BITMASKS) >= {'default', 'hard'}


def test_a_flagged_cadence_without_a_flux_is_not_counted_as_removed(tmp_path, monkeypatch):
    """SPOC leaves the flux of nearly every flagged cadence empty: only a flagged one that had a flux was removed by the mask."""
    monkeypatch.chdir(tmp_path)
    table = tess_table([0, 4, 512, 0, 128, 4096, 0])
    for i in (1, 4, 5, 6):                                    # two that the mask names, one that it does not, and one with no flag
        table['PDCSAP_FLUX'][i] = np.nan
    mission = TessMission('X b', 'run', bitmask='default')
    mission._save(table, 'tess-x')
    assert mission.masked[0][1:] == (1, 4, 7)


# --- an omega of 90 that the archive states is not "no omega" -------------------------------------------------------

def build(name, rows, mode=True):
    catalog = SimpleNamespace(nasa=rows, eu=rows, org=rows, oec=rows, spearnet=rows, spearnet_uncoupled=rows.iloc[:0],
                              tic=lambda n: 'N/A', ensure_org=lambda: None)
    b = PriorBuilder(name, archive='nasa', catalog=catalog, fit_eccentricity=mode)
    summary = b.build()
    return b, {r['Parameter']: (r['Distribution'], r['Input A'], r['Input B']) for _, r in summary.iterrows()}


def with_omega(omega, error):
    return ROWS.assign(pl_orblper=np.where(ROWS.pl_name == SIGNIFICANT, omega, ROWS.pl_orblper),
                       pl_orblpererr1=np.where(ROWS.pl_name == SIGNIFICANT, error, ROWS.pl_orblpererr1))


def test_an_omega_of_90_with_a_stated_error_is_an_omega_and_the_eccentricity_is_fitted():
    b, p = build(SIGNIFICANT, with_omega(90.0, 8.0))
    assert p['ecc'] == ('gaussian', 0.35, pytest.approx(0.175))
    assert p['w'] == ('gaussian', 90.0, pytest.approx(45.0))


@pytest.mark.parametrize('omega, error', [(90.0, np.nan), (np.nan, np.nan), (0.0, np.nan)])
def test_an_omega_the_archive_does_not_know_still_means_a_circular_orbit(omega, error):
    """90 with no error is the placeholder the archive uses for 'unknown' (18 of the 20 NASA rows with e above 0 and omega 90)."""
    b, p = build(SIGNIFICANT, with_omega(omega, error))
    assert p['ecc'] == ('fixed', 0, '') and p['w'] == ('fixed', 90, '')


def test_a_real_omega_is_unchanged():
    b, p = build(SIGNIFICANT, ROWS)
    assert p['w'][:2] == ('gaussian', 201.0) and p['ecc'][0] == 'gaussian'


# --- the prompt for missing priors names them, and does not die of an EOFError ---------------------------------------

def fake_run(edit_priors=False):
    from firefly.retrieval import Retrieval
    run = SimpleNamespace(config=SimpleNamespace(edit_priors=edit_priors), exo_folder='firefly_runs/X b', priors_edited=False)
    return run, lambda repack: Retrieval.check_priors(run, repack)


def priors_table(inc_missing):
    return pd.DataFrame([['P', 'gaussian', 4.0, 0.004, ''], ['inc', 'gaussian', np.nan if inc_missing else 87.0, np.nan if inc_missing else 17.0, ''],
                         ['a', 'gaussian', 0.05, 0.01, '']], columns=['Parameter', 'Distribution', 'Input A', 'Input B', 'Filter'])


def test_the_message_names_the_missing_parameter(monkeypatch, capsys):
    run, check = fake_run()
    monkeypatch.setattr('builtins.input', lambda prompt='': 'y')
    check(priors_table(inc_missing=True))
    assert 'Missing values detected in the priors for inc' in capsys.readouterr().out and run.priors_edited


def test_auto_false_with_nothing_missing_does_not_claim_a_value_is_missing(monkeypatch, capsys):
    run, check = fake_run(edit_priors=True)
    monkeypatch.setattr('builtins.input', lambda prompt='': 'y')
    check(priors_table(inc_missing=False))
    out = capsys.readouterr().out
    assert 'Missing values' not in out and 'Priors located at' in out


def test_no_terminal_gives_a_clear_stop_not_an_eoferror(monkeypatch):
    run, check = fake_run()

    def eof(prompt=''):
        raise EOFError
    monkeypatch.setattr('builtins.input', eof)
    with pytest.raises(SystemExit, match=r'no terminal to ask.*missing: inc|missing: inc.*no terminal to ask'):
        check(priors_table(inc_missing=True))


def test_nothing_missing_and_auto_asks_nothing(monkeypatch):
    run, check = fake_run()
    monkeypatch.setattr('builtins.input', lambda prompt='': (_ for _ in ()).throw(AssertionError('asked')))
    check(priors_table(inc_missing=False))
    assert not run.priors_edited


# --- smaller things -------------------------------------------------------------------------------------------------

def test_an_archive_error_of_none_or_text_is_a_missing_error_not_a_crash():
    from firefly.prior import ephemeris_source
    row = pd.Series({'pl_tranmid': 2459000.5, 'pl_orbper': 4.0, 'pl_tranmiderr1': None, 'pl_orbpererr1': 'n/a'})
    eph = ephemeris_source._nasa(row)
    assert eph is not None and eph.P == 4.0 and np.isnan(eph.t0_err) and np.isnan(eph.P_err)
    ok = ephemeris_source._nasa(pd.Series({'pl_tranmid': 2459000.5, 'pl_orbper': 4.0, 'pl_tranmiderr1': -0.001, 'pl_orbpererr1': 2e-6}))
    assert ok.t0_err == 0.001 and ok.P_err == 2e-6


def test_the_hst_settings_are_written_before_the_first_visit_is_given(tmp_path, monkeypatch):
    import importlib.util
    spec = importlib.util.spec_from_file_location('test_hst', Path(__file__).parent / 'test_hst.py')
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    from firefly.missions import FilterSet, HstMission
    helpers.fake_reduction(tmp_path, monkeypatch, visits=(0, 1))
    generator = HstMission('WASP-43 b', str(tmp_path / 'run')).presplit(FilterSet())
    next(generator)                                      # one visit taken, the generator not drained
    assert (tmp_path / 'run' / 'hst_settings.json').is_file()


def external(tmp_path, table):
    from firefly.missions import ExternalMission
    path = tmp_path / 'x.csv'
    table.to_csv(path, index=False)
    entry = dict(path=str(path), format='csv', time_system='BJD_TDB', filters={'a b': [500, 600], 'a_b': [600, 700]},
                 columns=dict(time='Time', flux='Flux', error='Flux err', epoch='Epoch', filter='Filter'))
    return ExternalMission('X b', str(tmp_path / 'run'), [entry])


def curve(filter_value, epoch, n=30):
    return pd.DataFrame({'Time': np.linspace(2459000.0, 2459000.2, n), 'Flux': 1.0, 'Flux err': 1e-3, 'Epoch': epoch, 'Filter': filter_value})


def test_two_filter_values_that_make_one_file_name_are_refused_not_overwritten(tmp_path):
    from firefly.missions import FilterSet
    table = pd.concat([curve('a b', 0), curve('a_b', 0)])
    with pytest.raises(ValueError, match="'a b' and 'a_b'.*would both be written"):
        list(external(tmp_path, table).presplit(FilterSet()))


def test_a_missing_epoch_is_named_not_an_int_of_nan(tmp_path):
    from firefly.missions import FilterSet
    table = curve('a b', 0)
    table.loc[3, 'Epoch'] = np.nan
    with pytest.raises(ValueError, match="1 rows have no value in the epoch column 'Epoch'"):
        list(external(tmp_path, table).presplit(FilterSet()))


# --- ADR 0034: curves at the wrong flux level ------------------------------------------------------------------------

LEVELS = Path(__file__).parent / 'fixtures' / 'curve_levels'


def test_the_saved_wasp127b_curves_say_which_are_at_the_wrong_level():
    """Real curves of the test A run that fitted no transit (medians 0.60 and 1.16 for epochs 1 and 13)."""
    from firefly.analysis.alignment import curve_levels, wrong_level
    levels = curve_levels(str(LEVELS / 'wasp127b'))
    assert levels['epoch'].tolist() == [0, 1, 2, 13]
    assert levels['median'].round(2).tolist() == [1.0, 0.6, 1.0, 1.16]
    lines = wrong_level(levels, ['TESS'])
    assert len(lines) == 1 and "Filter 'TESS': 2 of 4 lightcurves" in lines[0] and 'epochs 1, 13' in lines[0]
    assert 'medians 0.60 to 1.16' in lines[0] and 'should not be trusted' in lines[0]


def test_curves_of_a_fit_that_is_a_transit_do_not_warn():
    from firefly.analysis.alignment import curve_levels, wrong_level
    levels = curve_levels(str(LEVELS / 'wasp39b'))
    assert len(levels) == 2 and (levels['median'] - 1).abs().max() < 0.01
    assert wrong_level(levels, ['TESS']) == []


def test_a_folder_without_curves_has_no_levels():
    from firefly.analysis.alignment import curve_levels
    assert curve_levels('/nonexistent/folder') is None


def test_the_check_writes_the_levels_and_warns(tmp_path, capsys):
    import shutil
    from firefly.retrieval import Retrieval
    folder = tmp_path / 'firefly_runs' / 'X b'
    shutil.copytree(LEVELS / 'wasp127b', folder)
    for bound in (None, 0.05):              # the advice to use it is not given to a fit that did
        run = SimpleNamespace(exo_folder=str(folder), config=SimpleNamespace(level_bound=bound))
        lines = Retrieval.check_curve_levels(run, ['TESS'])
        out = ' '.join(capsys.readouterr().out.split())
        assert len(lines) == 1 and out.count('Warning: Filter') == 1 and 'to vary widely' in out and ('repeat the fit with level_bound=0.05' in out) is (bound is None)
    assert pd.read_csv(folder / 'curve_levels.csv')['epoch'].tolist() == [0, 1, 2, 13]


def test_a_failure_inside_the_check_is_printed_not_raised(tmp_path, monkeypatch, capsys):
    from firefly import retrieval
    from firefly.retrieval import Retrieval

    def boom(folder):
        raise RuntimeError('unreadable')
    monkeypatch.setattr(retrieval.checks, 'curve_levels', boom)
    assert Retrieval.check_curve_levels(SimpleNamespace(exo_folder=str(tmp_path)), ['TESS']) == []
    assert 'Unable to check the levels' in capsys.readouterr().out


def test_a_clean_run_prints_nothing(tmp_path, capsys):
    import shutil
    from firefly.retrieval import Retrieval
    folder = tmp_path / 'X b'
    shutil.copytree(LEVELS / 'wasp39b', folder)
    assert Retrieval.check_curve_levels(SimpleNamespace(exo_folder=str(folder)), ['TESS']) == []
    assert capsys.readouterr().out == ''


def test_the_pipeline_runs_the_level_check_after_the_fit():
    """The run method is too heavy to execute here: check that it calls it, after the fit and before post_process."""
    import inspect
    from firefly.retrieval import Retrieval
    source = inspect.getsource(Retrieval.run)
    assert 'self.check_curve_levels(' in source
    assert source.index('self.fit(') < source.index('self.check_curve_levels(') < source.index('self.post_process(')
