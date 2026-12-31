"""
When a fit lets the eccentricity vary (ADRs 0020 and 0024), on real NASA archive rows
(tests/fixtures/nasa_eccentricity_rows.csv) and real exoplanet.eu rows (eu_eccentricity_rows.csv). No network.
"""
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from firefly import priors
from firefly.prior import archive
from firefly.config import FitConfig
from firefly.retrieval import Retrieval
from firefly.prior.builder import ECC_SIGNIFICANCE, PriorBuilder

ROWS = pd.read_csv(Path(__file__).parent / 'fixtures' / 'nasa_eccentricity_rows.csv')
NOT_SIGNIFICANT = 'HAT-P-26 b'      # e 0.12 +- 0.06: 2 errors
SIGNIFICANT = 'HAT-P-17 b'          # e 0.35 +- 0.01: 35 errors


def build(name, mode, archive='nasa', rows=ROWS, save=False, transit_only=False):
    """The priors Firefly makes for `name`, as (builder, {parameter: (distribution, A, B)})."""
    table = rows.copy()
    catalog = SimpleNamespace(nasa=table, eu=table, org=table, oec=table, spearnet=table,
                              spearnet_uncoupled=table.iloc[:0], tic=lambda n: 'N/A', ensure_org=lambda: None)
    b = PriorBuilder(name, archive=archive, catalog=catalog, fit_eccentricity=mode, transit_only=transit_only)
    summary = b.build(save=save)
    return b, {r['Parameter']: (r['Distribution'], r['Input A'], r['Input B'])
               for _, r in summary.iterrows()}


def assert_circular(priors):
    assert priors['ecc'] == ('fixed', 0, '') and priors['w'] == ('fixed', 90, '')


def test_an_eccentricity_that_is_not_a_detection_is_fixed_at_zero():
    b, priors = build(NOT_SIGNIFICANT, None)
    assert_circular(priors)
    assert 'fixed at 0' in b.ecc_note and 'e = 0.12 +- 0.06' in b.ecc_note
    assert 'To fit it, use fit_eccentricity=True.' in b.ecc_note


def test_a_detected_eccentricity_is_still_fitted():
    b, priors = build(SIGNIFICANT, None)
    assert priors['ecc'] == ('gaussian', 0.35, pytest.approx(0.175))
    assert priors['w'][:2] == ('gaussian', 201.0)
    assert 'Eccentricity fitted' in b.ecc_note


def test_without_an_error_nothing_changes():
    b, priors = build('HIP 63242 b', None)           # e 0.23, no error, no limit flag
    assert priors['ecc'] == ('gaussian', 0.23, pytest.approx(0.115))
    assert 'without an error' in b.ecc_note


@pytest.mark.parametrize('error', [0.0, float('nan')])
def test_a_zero_or_missing_error_is_not_a_test(error):
    rows = ROWS.assign(pl_orbeccenerr1=error, pl_orbeccenerr2=error)
    b, priors = build(NOT_SIGNIFICANT, None, rows=rows)
    assert priors['ecc'][0] == 'gaussian' and 'without an error' in b.ecc_note


@pytest.mark.parametrize('multiple, distribution', [(ECC_SIGNIFICANCE, 'gaussian'),
                                                    (ECC_SIGNIFICANCE - 0.01, 'fixed')])
def test_the_boundary_counts_as_a_detection(multiple, distribution):
    rows = ROWS.assign(pl_orbeccen=multiple * 0.04, pl_orbeccenerr1=0.04, pl_orbeccenerr2=-0.04)
    assert build(NOT_SIGNIFICANT, None, rows=rows)[1]['ecc'][0] == distribution


def test_true_keeps_the_archive_priors_as_before():
    b, priors = build(NOT_SIGNIFICANT, True)
    assert priors['ecc'] == ('gaussian', 0.12, pytest.approx(0.06))
    assert priors['w'] == ('gaussian', 46.0, pytest.approx(23.0))
    assert b.ecc_note == ''


def test_false_fixes_even_a_detected_eccentricity():
    b, priors = build(SIGNIFICANT, False)
    assert_circular(priors)
    assert 'fit_eccentricity=False' in b.ecc_note


@pytest.mark.parametrize('archive', ['org', 'all', 'spearnet'])
def test_the_test_is_only_applied_where_the_error_belongs_to_the_value(archive, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                       # 'all' writes firefly_runs/data/all.csv.gz
    (tmp_path / 'firefly_runs' / 'data').mkdir(parents=True)
    # the frame here does carry an error, so it is the archive's name that stops the rule
    b, priors = build(NOT_SIGNIFICANT, None, archive=archive)
    assert priors['ecc'][0] == 'gaussian' and f"'{archive}' archive" in b.ecc_note


def test_the_default_is_the_old_behaviour():
    catalog = SimpleNamespace(nasa=ROWS, eu=ROWS, org=ROWS, oec=ROWS, spearnet=ROWS,
                              spearnet_uncoupled=ROWS.iloc[:0], tic=lambda n: 'N/A')
    summary = PriorBuilder(NOT_SIGNIFICANT, archive='nasa', catalog=catalog).build()
    assert summary.set_index('Parameter').loc['ecc', 'Distribution'] == 'gaussian'


def test_priors_called_by_hand_is_the_old_behaviour(monkeypatch):
    catalog = SimpleNamespace(nasa=ROWS, eu=ROWS, org=ROWS, oec=ROWS, spearnet=ROWS,
                              spearnet_uncoupled=ROWS.iloc[:0], tic=lambda n: 'N/A')
    monkeypatch.setattr(archive, 'catalog', catalog)
    summary = priors(NOT_SIGNIFICANT, archive='nasa', user=False)[7]
    assert summary.set_index('Parameter').loc['ecc', 'Distribution'] == 'gaussian'


@pytest.mark.parametrize('mode', [None, False])
def test_a_priors_file_that_exists_is_kept_and_the_note_says_so(tmp_path, monkeypatch, mode):
    monkeypatch.chdir(tmp_path)
    folder = tmp_path / 'firefly_runs' / NOT_SIGNIFICANT
    folder.mkdir(parents=True)
    mine = 'Parameter,Distribution,Input_A,Input_B,Filter\necc,gaussian,0.2,0.1,\n'
    path = folder / f'{NOT_SIGNIFICANT} Priors.csv'
    path.write_text(mine)
    b, _ = build(NOT_SIGNIFICANT, mode, save=True)
    assert path.read_text() == mine
    assert 'already exists' in b.ecc_note and 'fixed at 0' not in b.ecc_note


@pytest.mark.parametrize('mode', [None, False])
def test_a_circular_planet_has_nothing_to_say_about_an_existing_file(tmp_path, monkeypatch, mode):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'firefly_runs' / NOT_SIGNIFICANT).mkdir(parents=True)
    rows = ROWS.assign(pl_orbeccen=0.0)
    build(NOT_SIGNIFICANT, mode, rows=rows, save=True)
    assert build(NOT_SIGNIFICANT, mode, rows=rows, save=True)[0].ecc_note == ''


def test_a_new_priors_file_holds_the_circular_orbit(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'firefly_runs' / NOT_SIGNIFICANT).mkdir(parents=True)
    build(NOT_SIGNIFICANT, None, save=True)
    saved = pd.read_csv(tmp_path / 'firefly_runs' / NOT_SIGNIFICANT / f'{NOT_SIGNIFICANT} Priors.csv'
                        ).set_index('Parameter')
    assert tuple(saved.loc['ecc', ['Distribution', 'Input_A']]) == ('fixed', 0)
    assert tuple(saved.loc['w', ['Distribution', 'Input_A']]) == ('fixed', 90)


class Stop(Exception):
    pass


def asked_for(monkeypatch, tmp_path, cls, **settings):
    """What `cls`.run() asks priors() for; the run is stopped there."""
    seen = {}

    def fake(name, **kw):
        seen.update(kw)
        raise Stop

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr('firefly.retrieval.priors', fake)
    config = FitConfig(**settings)
    config.resolve()
    with pytest.raises(Stop):
        cls(NOT_SIGNIFICANT, config).run()
    return seen['fit_eccentricity'], seen['transit_only']


@pytest.mark.parametrize('value', [None, True, False])
def test_a_multi_mission_fit_passes_the_setting_on(monkeypatch, tmp_path, value):
    assert asked_for(monkeypatch, tmp_path, Retrieval, mission='jwst', fit_eccentricity=value) == (value, False)


@pytest.mark.parametrize('value', [None, True, False])
def test_a_tess_only_fit_passes_the_setting_on_and_says_it_has_only_transits(monkeypatch, tmp_path, value):
    assert asked_for(monkeypatch, tmp_path, Retrieval, fit_eccentricity=value) == (value, True)


@pytest.mark.parametrize('value', ['no', 0, 1])
def test_only_none_true_and_false_are_accepted(value):
    with pytest.raises(ValueError, match='fit_eccentricity'):
        FitConfig(mission='jwst', fit_eccentricity=value).resolve()


@pytest.mark.parametrize('value', [None, False, True])
def test_a_tess_only_run_no_longer_says_the_setting_does_nothing(capsys, value):
    FitConfig(fit_eccentricity=value).resolve()
    assert 'fit_eccentricity only applies' not in capsys.readouterr().out


# ---------------------------------------------------------------------------------------------------------
# ADR 0039: a fit of transits alone fixes a circular orbit
# ---------------------------------------------------------------------------------------------------------
def test_transits_alone_never_fit_the_eccentricity_and_say_why():
    """HAT-P-17 b's e is 35 errors from zero in the archive; ADR 0020 keeps it free, a TESS-only fit makes a circle and converts it (ADR 0066); HAT-P-26 b's is not significant."""
    b, p = build(SIGNIFICANT, None)
    assert p['ecc'][0] == 'gaussian'                                                   # the earlier rule, for a fit with other data
    b, p = build(SIGNIFICANT, None, transit_only=True)
    assert_circular(p)
    assert b.orbit['ecc'] == 0.35 and b.orbit['w'] == 201.0
    b, p = build(NOT_SIGNIFICANT, None, transit_only=True)
    assert_circular(p)
    assert 'cannot be measured from transits alone' in b.ecc_note and 'To fit it, use fit_eccentricity=True.' in b.ecc_note


def test_transits_alone_still_fit_it_when_asked_and_false_says_its_own_reason():
    b, p = build(SIGNIFICANT, True, transit_only=True)
    assert p['ecc'][0] == 'gaussian' and p['w'][0] == 'gaussian'
    b, p = build(SIGNIFICANT, False, transit_only=True)
    assert_circular(p)
    assert 'fit_eccentricity=False' in b.ecc_note and 'ADR 0039' not in b.ecc_note


def test_transits_alone_say_nothing_for_a_planet_that_is_circular_already():
    rows = ROWS.copy()
    rows.loc[rows.pl_name == NOT_SIGNIFICANT, ['pl_orbeccen']] = 0.0
    b, p = build(NOT_SIGNIFICANT, None, rows=rows, transit_only=True)
    assert_circular(p)
    assert b.ecc_note == ''


# ---------------------------------------------------------------------------------------------------------
# ADR 0024: limits, the error towards zero, exoplanet.eu, and a cache without the new columns
# ---------------------------------------------------------------------------------------------------------
UPPER_LIMIT = 'HAT-P-18 b'    # Bonomo et al. print e < 0.087; NASA gives a value, no error and pl_orbeccenlim 1
LOWER_LIMIT = 'TOI-3457 b'    # pl_orbeccenlim -1
UPPER_SAYS_CIRCULAR = 'HD 93351 c'   # e 0.109, errors +0.046 / -0.041: 2.37 sigma above, 2.66 towards zero
LOWER_SAYS_CIRCULAR = 'omi UMa b'    # e 0.149, errors +0.044 / -0.079: 3.39 sigma above, 1.89 towards zero
NO_FLAG_NO_ERROR = 'HIP 63242 b'     # e 0.23 and nothing else
OLD_CACHE = ROWS.drop(columns=['pl_orbeccenerr2', 'pl_orbeccenlim'])   # a NASA file cached before this change


def test_an_upper_limit_is_not_a_detection():
    b, priors = build(UPPER_LIMIT, None)
    assert_circular(priors)
    assert 'upper limit' in b.ecc_note and 'fixed at 0' in b.ecc_note


def test_an_upper_limit_is_kept_when_asked():
    b, priors = build(UPPER_LIMIT, True)
    assert priors['ecc'][0] == 'gaussian' and b.ecc_note == ''


def test_a_lower_limit_stays_free_and_says_so():
    b, priors = build(LOWER_LIMIT, None)
    assert priors['ecc'][0] == 'gaussian' and 'lower limit' in b.ecc_note


def test_a_value_with_no_error_and_no_flag_is_still_left_alone():
    b, priors = build(NO_FLAG_NO_ERROR, None)
    assert priors['ecc'][0] == 'gaussian' and 'without an error' in b.ecc_note


def test_the_error_towards_zero_decides():
    assert build(UPPER_SAYS_CIRCULAR, None)[1]['ecc'][0] == 'gaussian'      # the upper error alone would fix it
    assert_circular(build(LOWER_SAYS_CIRCULAR, None)[1])                      # the upper error alone would keep it


def test_with_no_lower_error_the_upper_one_is_used():
    rows = ROWS.assign(pl_orbeccenerr2=float('nan'))
    assert_circular(build(UPPER_SAYS_CIRCULAR, None, rows=rows)[1])
    assert build(LOWER_SAYS_CIRCULAR, None, rows=rows)[1]['ecc'][0] == 'gaussian'


@pytest.mark.parametrize('name', [UPPER_LIMIT, UPPER_SAYS_CIRCULAR, NOT_SIGNIFICANT, SIGNIFICANT, NO_FLAG_NO_ERROR])
def test_a_nasa_file_cached_before_the_new_columns_behaves_as_before(name):
    b, priors = build(name, None, rows=OLD_CACHE)
    upper_error_circular = {UPPER_SAYS_CIRCULAR, NOT_SIGNIFICANT}
    assert (priors['ecc'][0] == 'fixed') == (name in upper_error_circular)       # incl. HAT-P-18 b: no flag, no error


EU_ROWS = Path(__file__).parent / 'fixtures' / 'eu_eccentricity_rows.csv'


def eu_table():
    """exoplanet.eu's rows, read by the loader and given the common columns."""
    frame = archive.ArchiveCatalog._read_eu(str(EU_ROWS))
    return archive.ArchiveCatalog._tag(frame, pd.DataFrame(columns=ROWS.columns.tolist()), 'EU')   # as load() does


def test_the_loader_keeps_exoplanet_eus_error_towards_zero():
    frame = archive.ArchiveCatalog._read_eu(str(EU_ROWS)).set_index('pl_name')
    assert frame.loc['GJ 436 b', 'pl_orbeccen'] == pytest.approx(0.1912)
    assert frame.loc['GJ 436 b', 'pl_orbeccenerr2'] == pytest.approx(0.0571)       # eccentricity_error_min
    assert pd.isna(frame.loc['HAT-P-17 b', 'pl_orbeccenerr2'])


@pytest.mark.parametrize('name, distribution', [('HAT-P-26 b', 'fixed'),      # 0.124 +- 0.06: 2.07 sigma
                                                ('GJ 436 b', 'gaussian'),      # 0.1912 / 0.0571: 3.35 sigma
                                                ('HAT-P-17 b', 'gaussian')])   # no error: left alone
def test_the_rule_now_applies_to_exoplanet_eu(name, distribution):
    table = eu_table()
    catalog = SimpleNamespace(nasa=ROWS, eu=table, org=table, oec=table, spearnet=table,
                              spearnet_uncoupled=table.iloc[:0], tic=lambda n: 'N/A')
    summary = PriorBuilder(name, archive='eu', catalog=catalog, fit_eccentricity=None).build()
    assert summary.set_index('Parameter').loc['ecc', 'Distribution'] == distribution


def test_asking_for_the_org_archive_downloads_it_once(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    asked = []
    table = ROWS
    catalog = SimpleNamespace(nasa=table, eu=table, org=table, oec=table, spearnet=table,
                              spearnet_uncoupled=table.iloc[:0], tic=lambda n: 'N/A',
                              ensure_org=lambda: asked.append(True))
    PriorBuilder(NOT_SIGNIFICANT, archive='org', catalog=catalog, fit_eccentricity=True).build()
    PriorBuilder(NOT_SIGNIFICANT, archive='nasa', catalog=catalog, fit_eccentricity=True).build()
    assert asked == [True]


def test_the_limit_flag_is_nasas_alone():
    # the same row seen through exoplanet.eu carries no flag of its own: it is judged by its error (none here)
    b, priors = build(UPPER_LIMIT, None, archive='eu')
    assert priors['ecc'][0] == 'gaussian' and 'without an error' in b.ecc_note
