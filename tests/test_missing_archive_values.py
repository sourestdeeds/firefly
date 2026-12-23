"""
ADR 0035: a planet whose archive row lacks an inclination or a semi-major axis gets them derived, and only then. Six real NASA rows
(tests/fixtures/nasa_missing_rows.csv), one for each case, and a complete row (HAT-P-17 b) as the control. No network, no fit.
"""
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly.prior_builder import PriorBuilder

HERE = Path(__file__).parent / 'fixtures'
MISSING = pd.read_csv(HERE / 'nasa_missing_rows.csv')
COMPLETE = pd.read_csv(HERE / 'nasa_eccentricity_rows.csv')
RJ_RS, AU_RS = 71492000 / 6.957e8, 215.032


def build(name, rows):
    catalog = SimpleNamespace(nasa=rows, eu=rows, org=rows, oec=rows, spearnet=rows, spearnet_uncoupled=rows.iloc[:0],
                              tic=lambda n: 'N/A', ensure_org=lambda: None)
    b = PriorBuilder(name, archive='nasa', catalog=catalog, fit_eccentricity=False)
    table = b.build()
    return b, {r['Parameter']: (r['Distribution'], r['Input A'], r['Input B']) for _, r in table.iterrows()}


def row(name):
    return MISSING[MISSING.pl_name == name].iloc[0]


def kepler_a(r):
    return (r.st_mass * (r.pl_orbper / 365.25) ** 2) ** (1 / 3)


def duration_inclination(r, a_au):
    """Winn 2010, Eq. 14 solved for b, written out independently of the code under test."""
    a = a_au * AU_RS / r.st_rad
    k = r.pl_radj * RJ_RS / r.st_rad
    s = math.sin(math.pi * (r.pl_trandur / 24.) / r.pl_orbper)
    b2 = ((1 + k) ** 2 - (a * s) ** 2) / (1 - s ** 2)
    return math.degrees(math.acos(math.sqrt(b2) / a))


def test_a_planet_with_every_value_is_unchanged():
    b, p = build('HAT-P-17 b', COMPLETE)
    r = COMPLETE[COMPLETE.pl_name == 'HAT-P-17 b'].iloc[0]
    assert p['inc'] == ('gaussian', r.pl_orbincl, pytest.approx(0.2 * r.pl_orbincl))
    assert p['a'] == ('gaussian', r.pl_orbsmax, pytest.approx(0.2 * r.pl_orbsmax))
    assert b.derived == []


def test_no_inclination_but_a_duration_gives_the_inclination_the_duration_implies():
    r = row('TOI-1442 b')
    assert np.isnan(r.pl_orbincl) and r.pl_trandur > 0 and r.pl_orbsmax > 0
    b, p = build('TOI-1442 b', MISSING)
    assert p['a'][1] == pytest.approx(r.pl_orbsmax)                       # the archive's a is kept
    assert p['inc'][0] == 'gaussian' and p['inc'][1] == pytest.approx(duration_inclination(r, r.pl_orbsmax), abs=1e-3)
    assert p['inc'][2] == pytest.approx(3.0)
    assert 'calculated from the transit duration' in b.derived[0]


def test_no_inclination_and_no_duration_gives_the_population():
    r = row('HD 90156 b')
    assert np.isnan(r.pl_orbincl) and np.isnan(r.pl_trandur)
    b, p = build('HD 90156 b', MISSING)
    assert p['inc'] == ('gaussian', pytest.approx(88.7), pytest.approx(5.0))
    assert 'typical of the planets in the archive' in b.derived[0] and 'no transit duration' in b.derived[0]


def test_a_duration_too_long_for_any_orbit_gives_the_population_too():
    b, p = build('TOI-1823 b', MISSING)
    r = row('TOI-1823 b')
    assert r.pl_trandur > 0 and np.isnan(r.pl_orbincl)
    assert p['inc'] == ('gaussian', pytest.approx(88.7), pytest.approx(5.0))
    assert 'typical of the planets in the archive' in b.derived[0] and 'longer than a central transit' in b.derived[0]


def test_no_semi_major_axis_gives_keplers_third_law_and_keeps_the_archive_inclination():
    r = row('TOI-1269 c')
    assert np.isnan(r.pl_orbsmax) and r.pl_orbincl > 0
    b, p = build('TOI-1269 c', MISSING)
    assert p['a'][1] == pytest.approx(kepler_a(r), rel=1e-9) and p['a'][2] == pytest.approx(0.2 * kepler_a(r))
    assert p['inc'] == ('gaussian', pytest.approx(r.pl_orbincl), pytest.approx(0.2 * r.pl_orbincl))
    assert "Kepler's third law" in b.derived[0]


def test_no_a_and_no_inclination_uses_the_derived_a_for_the_inclination():
    r = row('TOI-786 b')
    assert np.isnan(r.pl_orbsmax) and np.isnan(r.pl_orbincl) and r.pl_trandur > 0
    b, p = build('TOI-786 b', MISSING)
    a = kepler_a(r)
    assert p['a'][1] == pytest.approx(a)
    assert p['inc'][1] == pytest.approx(duration_inclination(r, a), abs=1e-3) and p['inc'][2] == pytest.approx(3.0)
    assert len(b.derived) == 2


def test_nothing_can_be_derived_without_the_stellar_mass_and_the_prompt_names_it():
    from firefly.retrieval import MultiRetrieval
    r = row('TOI-1814 b')
    assert np.isnan(r.st_mass) and np.isnan(r.pl_orbsmax)
    b, p = build('TOI-1814 b', MISSING)
    assert np.isnan(p['a'][1]) and b.derived == []
    run = SimpleNamespace(config=SimpleNamespace(edit_priors=False), exo_folder='x', priors_edited=False)
    summary = b.summary()
    import builtins
    asked = []
    original = builtins.input
    builtins.input = lambda prompt='': asked.append(prompt) or 'y'
    try:
        MultiRetrieval.check_priors(run, summary)
    finally:
        builtins.input = original
    assert asked and run.priors_edited


def test_the_spearnet_archive_is_never_derived_for():
    """Its rows hold fitted values and the radius column is Rp/R*, so the formulas do not apply."""
    fake = SimpleNamespace(archive='spearnet', a=np.nan, inc=np.nan, ms=1.0, P=3.0, rp=0.1, rs=1.0, t14=100., t14_given=True, derived=[],
                           inc_source='archive')
    PriorBuilder.derive_geometry(fake)
    assert np.isnan(fake.a) and np.isnan(fake.inc) and fake.derived == []
