"""ADR 0051: a prior on a/R* whose centre and width come from the star."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly.config import FitConfig
from firefly.prior_builder import A_WIDTH, MASS_FLOOR, RADIUS_FLOOR, PriorBuilder, a_from_kepler, star_width

FLOOR = np.hypot(MASS_FLOOR / 3, RADIUS_FLOOR)


def test_the_width_is_keplers_law_with_the_published_floors():
    assert (MASS_FLOOR, RADIUS_FLOOR) == (0.05, 0.042) and FLOOR == pytest.approx(0.0452, abs=1e-4)
    assert star_width(0.01, 0.005) == star_width(np.nan, np.nan) == star_width(0., 0.) == pytest.approx(FLOOR)
    assert star_width(0.12, 0.06) == pytest.approx(np.hypot(0.04, 0.06))              # the stated errors where they are larger
    assert star_width(0., 0., 0.1) == pytest.approx(np.hypot(FLOOR, 0.1))
    assert star_width(0.9, 0.5) == A_WIDTH                                            # never wider than the old rule


def rows(**changes):
    """HD 3167 b as NASA has it (2026-12-21), the star's errors included."""
    row = dict(pl_name='HD 3167 b', tic_id='TIC 318707987', pl_orbper=0.959641, pl_orbsmax=0.01814, pl_radj=0.149, pl_bmasse=5., pl_bmassj=0.0158, pl_orbeccen=0., ttv_flag=0,
               st_teff=5261., st_rad=0.871, st_mass=0.864, st_met=0.04, st_logg=4.47, pl_tranmid=2457394.37, pl_trandur=1.62, st_tefferr1=60., st_raderr1=0.006, st_raderr2=-0.02,
               st_masserr1=0.05, st_masserr2=-0.02, st_meterr1=0.05, st_loggerr1=0.05, pl_orbincl=87.8, pl_orblper=np.nan, ra=8.7, dec=4.4, glat=-58., glon=115., sy_dist=47., sy_plx=21., sy_tmag=8.,
               pl_orbpererr1=1e-5, pl_tranmiderr1=1e-3, pl_orbsmaxerr1=1e-4, pl_radjerr1=0.005, pl_orbinclerr1=1.5, pl_orblpererr1=np.nan, pl_orbeccenerr1=np.nan, pl_orbeccenerr2=np.nan, pl_orbeccenlim=0.)
    return pd.DataFrame([{**row, **changes}])


def built(monkeypatch, table, **settings):
    nasa = table
    catalog = SimpleNamespace(nasa=nasa, eu=nasa, org=nasa, oec=nasa, spearnet=nasa, spearnet_uncoupled=nasa.iloc[:0], tic=lambda n: 'N/A')
    b = PriorBuilder('HD 3167 b', archive='nasa', catalog=catalog, fit_eccentricity=False, **settings)
    b.summary_table = b.build()
    return b


def test_only_the_row_of_a_changes_and_it_is_centred_on_the_star(monkeypatch):
    before, after = (built(monkeypatch, rows(), a_prior_width=w).summary_table for w in (0.2, 'star'))
    a0, a1 = (dict(zip(t.Parameter, zip(t['Input A'], t['Input B'])))['a'] for t in (before, after))
    centre = a_from_kepler(0.959641, 0.864)
    assert a0 == (0.01814, pytest.approx(0.2 * 0.01814))
    assert a1[0] == pytest.approx(centre) and a1[1] == pytest.approx(centre * np.hypot(0.05 / 0.864 / 3, RADIUS_FLOOR))        # the larger mass error, the radius floor
    same = lambda t: t[t.Parameter != 'a'].astype(str).values.tolist()
    assert same(before) == same(after)


def test_an_eccentricity_left_out_widens_it_and_a_star_with_no_mass_keeps_the_archives_a(monkeypatch):
    b = built(monkeypatch, rows(pl_orbeccen=0.1), a_prior_width='star')
    assert b._a_prior(b.a, True)[1] / b._a_prior(b.a, True)[0] > 0.1 > b._a_prior(b.a, False)[1] / b._a_prior(b.a, False)[0]
    b = built(monkeypatch, rows(st_mass=np.nan), a_prior_width='star')
    assert b._a_prior(0.018, True)[0] == 0.018


def test_an_archive_cached_before_the_errors_were_asked_for_uses_the_floors(monkeypatch):
    b = built(monkeypatch, rows().drop(columns=['st_masserr1', 'st_masserr2', 'st_raderr2', 'st_raderr1']).assign(st_raderr1=np.nan), a_prior_width='star')
    centre, width = b._a_prior(b.a, True)
    assert width / centre == pytest.approx(FLOOR)


def test_the_run_says_where_the_prior_comes_from(monkeypatch, capsys):
    b = built(monkeypatch, rows(pl_orbeccen=0.1), a_prior_width='star')
    b.report(b.summary_table)
    out = ' '.join(capsys.readouterr().out.split())
    assert "a prior from the star: a = 0.018" in out and "AU +- 11.0%" in out and 'mass 0.864 +- 5.8%, radius 0.871 +- 4.2%; e = 0.1 left out by a circular orbit; ADR 0051' in out


def test_star_is_accepted_and_other_words_are_not():
    FitConfig(a_prior_width='star').resolve()
    for bad in ('Star', 'density', None):
        with pytest.raises(ValueError, match="must be 'star' or a fraction"):
            FitConfig(a_prior_width=bad).resolve()
        with pytest.raises(ValueError, match="must be 'star' or a fraction"):
            PriorBuilder('HD 3167 b', a_prior_width=bad)
    assert FitConfig().a_prior_width == 0.2


def test_the_archive_is_asked_for_the_stars_errors():
    from firefly.archive import NASA_URL
    assert all(c in NASA_URL for c in ('st_masserr1', 'st_masserr2', 'st_raderr1', 'st_raderr2'))
