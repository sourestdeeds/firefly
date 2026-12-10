"""
When a fit lets the eccentricity vary (ADR 0020), on three real NASA archive rows
(tests/fixtures/nasa_eccentricity_rows.csv). No network.
"""
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from firefly import archive, priors
from firefly.config import FitConfig
from firefly.retrieval import MultiRetrieval, TessRetrieval
from firefly.prior_builder import ECC_SIGNIFICANCE, PriorBuilder

ROWS = pd.read_csv(Path(__file__).parent / 'fixtures' / 'nasa_eccentricity_rows.csv')
NOT_SIGNIFICANT = 'HAT-P-26 b'      # e 0.12 +- 0.06: 2 errors
SIGNIFICANT = 'HAT-P-17 b'          # e 0.35 +- 0.01: 35 errors
NO_ERROR = 'HAT-P-18 b'             # e 0.03, no error in the archive


def build(name, mode, archive='nasa', rows=ROWS, save=False):
    """The priors Firefly makes for `name`, as (builder, {parameter: (distribution, A, B)})."""
    table = rows.copy()
    catalog = SimpleNamespace(nasa=table, eu=table, org=table, oec=table, spearnet=table,
                              spearnet_uncoupled=table.iloc[:0], tic=lambda n: 'N/A')
    b = PriorBuilder(name, archive=archive, catalog=catalog, fit_eccentricity=mode)
    summary = b.build(save=save)
    return b, {r['Parameter']: (r['Distribution'], r['Input A'], r['Input B'])
               for _, r in summary.iterrows()}


def assert_circular(priors):
    assert priors['ecc'] == ('fixed', 0, '') and priors['w'] == ('fixed', 90, '')


def test_an_eccentricity_that_is_not_a_detection_is_fixed_at_zero():
    b, priors = build(NOT_SIGNIFICANT, None)
    assert_circular(priors)
    assert 'fixed at 0' in b.ecc_note and 'e = 0.12 +- 0.06' in b.ecc_note
    assert 'fit_eccentricity=True fits it' in b.ecc_note


def test_a_detected_eccentricity_is_still_fitted():
    b, priors = build(SIGNIFICANT, None)
    assert priors['ecc'] == ('gaussian', 0.35, pytest.approx(0.175))
    assert priors['w'][:2] == ('gaussian', 201.0)
    assert 'Eccentricity fitted' in b.ecc_note


def test_without_an_error_nothing_changes():
    b, priors = build(NO_ERROR, None)
    assert priors['ecc'] == ('gaussian', 0.03, pytest.approx(0.015))
    assert 'no error' in b.ecc_note


@pytest.mark.parametrize('error', [0.0, float('nan')])
def test_a_zero_or_missing_error_is_not_a_test(error):
    rows = ROWS.assign(pl_orbeccenerr1=error)
    b, priors = build(NOT_SIGNIFICANT, None, rows=rows)
    assert priors['ecc'][0] == 'gaussian' and 'no error' in b.ecc_note


@pytest.mark.parametrize('multiple, distribution', [(ECC_SIGNIFICANCE, 'gaussian'),
                                                    (ECC_SIGNIFICANCE - 0.01, 'fixed')])
def test_the_boundary_counts_as_a_detection(multiple, distribution):
    rows = ROWS.assign(pl_orbeccen=multiple * 0.04, pl_orbeccenerr1=0.04)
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


@pytest.mark.parametrize('archive', ['eu', 'org', 'all', 'spearnet'])
def test_the_test_is_only_applied_where_the_error_belongs_to_the_value(archive, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                       # 'all' writes firefly/data/all.csv.gz
    (tmp_path / 'firefly' / 'data').mkdir(parents=True)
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
    folder = tmp_path / 'firefly' / NOT_SIGNIFICANT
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
    (tmp_path / 'firefly' / NOT_SIGNIFICANT).mkdir(parents=True)
    rows = ROWS.assign(pl_orbeccen=0.0)
    build(NOT_SIGNIFICANT, mode, rows=rows, save=True)
    assert build(NOT_SIGNIFICANT, mode, rows=rows, save=True)[0].ecc_note == ''


def test_a_new_priors_file_holds_the_circular_orbit(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'firefly' / NOT_SIGNIFICANT).mkdir(parents=True)
    build(NOT_SIGNIFICANT, None, save=True)
    saved = pd.read_csv(tmp_path / 'firefly' / NOT_SIGNIFICANT / f'{NOT_SIGNIFICANT} Priors.csv'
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
    monkeypatch.setattr('firefly.retrieval.write_filter_path', lambda: None)
    config = FitConfig(**settings)
    config.resolve()
    with pytest.raises(Stop):
        cls(NOT_SIGNIFICANT, config).run()
    return seen['fit_eccentricity']


@pytest.mark.parametrize('value', [None, True, False])
def test_a_multi_mission_fit_passes_the_setting_on(monkeypatch, tmp_path, value):
    assert asked_for(monkeypatch, tmp_path, MultiRetrieval, mission='jwst', fit_eccentricity=value) is value


@pytest.mark.parametrize('value', [None, False])
def test_a_tess_only_fit_keeps_the_archive_eccentricity(monkeypatch, tmp_path, value):
    assert asked_for(monkeypatch, tmp_path, TessRetrieval, fit_eccentricity=value) is True


@pytest.mark.parametrize('value', ['no', 0, 1])
def test_only_none_true_and_false_are_accepted(value):
    with pytest.raises(ValueError, match='fit_eccentricity'):
        FitConfig(mission='jwst', fit_eccentricity=value).resolve()


@pytest.mark.parametrize('value, said', [(None, False), (False, True), (True, True)])
def test_a_tess_only_run_says_the_setting_does_nothing(capsys, value, said):
    FitConfig(fit_eccentricity=value).resolve()
    assert ('fit_eccentricity only applies' in capsys.readouterr().out) is said
