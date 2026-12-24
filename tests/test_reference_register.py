"""
The reference register (docs/reference-values.csv, roadmap 0.2): every number a test takes from a
paper is in it, read from the paper's raw text, and agrees with the register.
"""
import importlib.util
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
REGISTER = pd.read_csv(ROOT / 'docs' / 'reference-values.csv').set_index('id')


def module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / 'tests' / f'{name}.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_every_row_says_where_it_was_read_and_was_read_from_the_raw_text():
    assert REGISTER.tag.eq('raw').all()
    assert REGISTER.source.str.startswith(('arXiv:', 'doi:')).all() and REGISTER.location.notna().all()
    assert REGISTER.index.is_unique


def test_the_wasp43b_ephemeris_of_the_tests_is_eq_3_of_the_paper():
    real = module('test_real_data')
    assert real.PAPER_43 == (REGISTER.loc['a43_eq3_T0', 'value'], REGISTER.loc['a43_eq3_P', 'value'])
    ephemeris = module('test_ephemeris')
    assert ephemeris.PAPER_43_P == (REGISTER.loc['a43_eq3_P', 'value'], REGISTER.loc['a43_eq3_P', 'error_plus'])


def test_the_hatp26b_ephemeris_of_the_tests_is_eq_3_of_the_paper():
    real = module('test_real_data')
    assert real.EPHEMERIS == (REGISTER.loc['a26_eq3_T0', 'value'], REGISTER.loc['a26_eq3_P', 'value'])
    ephemeris = module('test_ephemeris')
    assert ephemeris.PAPER_26_P == (REGISTER.loc['a26_eq3_P', 'value'], REGISTER.loc['a26_eq3_P', 'error_plus'])


def test_the_values_the_adrs_compare_with_are_in_the_register():
    # ADR 0011: Table 6 of the TransitFit paper
    assert REGISTER.loc['hayes_t6_a', 'value'] == 4.951 and REGISTER.loc['hayes_t6_i', 'value'] == 82.44
    assert REGISTER.loc['hayes_t6_rp', 'value'] == 0.15764 and REGISTER.loc['hayes_t6_kreid_rp', 'value'] == 0.1597
    # ADR 0004: the paper's TESS values for WASP-43 b
    assert (REGISTER.loc['a43_t5_TESS_i', 'value'], REGISTER.loc['a43_t5_TESS_a', 'value']) == (82.03, 4.83)
    # the WASP-39 b values CLAUDE.md and ADR 0015 compare with: Maciejewski, Carter
    assert REGISTER.loc['mac_P', 'value'] == 4.0552765 and REGISTER.loc['car_P', 'value'] == 4.0552842


def test_the_significance_threshold_of_the_eccentricity_is_the_papers():
    from firefly.prior.builder import ECC_SIGNIFICANCE
    assert ECC_SIGNIFICANCE == REGISTER.loc['bonomo_ls', 'value']


def test_the_six_nirisss_pipelines_span_the_range_the_readme_quotes():
    a = REGISTER[REGISTER.index.str.match(r'fein_.*_a$')].value
    rp = REGISTER[REGISTER.index.str.match(r'fein_.*_rp$')].value
    assert (round(a.min(), 2), round(a.max(), 2)) == (11.37, 11.42)
    assert (round(rp.min(), 4), round(rp.max(), 4)) == (0.1451, 0.146)


def test_the_wasp127b_numbers_of_the_tests_are_table_3_of_hayes_et_al():
    t = module('test_wasp127b')
    assert t.CHEN_P == (REGISTER.loc['hayes_t3_chen_P', 'value'], REGISTER.loc['hayes_t3_chen_P', 'error_plus'])
    assert t.CHEN_T0 == (REGISTER.loc['hayes_t3_chen_t0', 'value'], REGISTER.loc['hayes_t3_chen_t0', 'error_plus'])
    assert t.CHEN_INC == REGISTER.loc['hayes_t3_chen_i', 'value']
    assert t.CHEN_A == REGISTER.loc['hayes_t3_chen_a', 'value']
    assert t.RP == REGISTER.loc['hayes_t3_cpl_rp_i', 'value']
