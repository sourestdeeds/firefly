"""ADR 0058: NASA's ephemeris is used when ExoClock's can no longer say when the transit is and NASA's can. The two of HD 3167 b are the archives' own (2026-12-22)."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly.prior import ephemeris_source as es
from firefly.prior.ephemeris_source import Ephemeris, candidates, measured_error, stale

NOW = 2461396.7                                   # 2026-12-22
EXO = Ephemeris('ExoClock', 2457394.3745, 4.0e-4, 0.959641, 1.2e-5)
NASA = Ephemeris('NASA', 2458925.98237, 2.6e-4, 0.95965451, 2.2e-7)


def catalog(exo=EXO, nasa=NASA):
    table = pd.DataFrame(dict(pl_name=['HD 3167 b'], pl_tranmid=[nasa.t0], pl_tranmiderr1=[nasa.t0_err], pl_orbper=[nasa.P], pl_orbpererr1=[nasa.P_err]))
    row = dict(t0=exo.t0, t0_err=exo.t0_err, P=exo.P, P_err=exo.P_err, ref='x')
    return SimpleNamespace(nasa=table, exoclock=pd.DataFrame([row]), exoclock_row=lambda name: row)


@pytest.fixture(autouse=True)
def at_the_date_of_the_find(monkeypatch):
    monkeypatch.setattr(es, 'today', lambda: NOW)


def test_the_errors_of_hd_3167_b_today():
    assert measured_error(EXO, NOW) == pytest.approx(147.8, abs=0.5) and measured_error(NASA, NOW) == pytest.approx(4.6, abs=0.2)
    fitted = 2460221.517988                       # the mid-time of the fit of 2026-12-22 (ADR 0047, E1)
    assert abs(NASA.nearest(fitted)[0] - fitted) * 1440 < 4 and abs(EXO.nearest(fitted)[0] - fitted) * 1440 > 55


def test_a_stale_exoclock_gives_way_and_the_run_says_why():
    default, other, note = candidates('HD 3167 b', catalog())
    assert default.source == 'NASA' and other is None and default.P == NASA.P
    assert note.startswith("Ephemeris from NASA, as the error of ExoClock has grown to 148 min today, compared with 5 min for NASA")


def test_asking_for_one_source_still_gives_it():
    assert candidates('HD 3167 b', catalog(), 'exoclock')[0].source == 'ExoClock' and candidates('HD 3167 b', catalog(), 'nasa')[0].source == 'NASA'


def error_of(source, minutes, factor):
    '''An ephemeris whose inflated error is `minutes` at any date.'''
    return Ephemeris(source, NOW, minutes / 1440 / factor, 1.0, 1e-12)


@pytest.mark.parametrize('exo, nasa, switched', [(9.9, 1.0, False), (10.1, 1.0, True), (20., 9.9, True), (20., 10.1, False), (1.0, 0.1, False)])
def test_the_two_limits(exo, nasa, switched):
    a, b = error_of('ExoClock', exo, 2.05), error_of('NASA', nasa, 5.17)
    assert stale(a, b, NOW) is switched
    default, other, _ = candidates('HD 3167 b', catalog(a, b))
    assert (default.source, other and other.source) == (('NASA', None) if switched else ('ExoClock', 'NASA'))


def test_nasa_without_errors_never_replaces_exoclock():
    default, other, _ = candidates('HD 3167 b', catalog(nasa=Ephemeris('NASA', NASA.t0, np.nan, NASA.P, np.nan)))
    assert default.source == 'ExoClock' and other is None


def test_the_priors_and_the_cuts_start_from_the_one_that_was_chosen(monkeypatch):
    from firefly.prior.builder import PriorBuilder
    from test_review_round3 import ROWS, SIGNIFICANT
    row = ROWS[ROWS.pl_name == SIGNIFICANT].iloc[0]
    exo = dict(t0=float(row.pl_tranmid) - 1000 * float(row.pl_orbper) - 0.2, t0_err=0.1, P=float(row.pl_orbper), P_err=1e-3, ref='x')
    rows = ROWS.assign(pl_tranmiderr1=1e-4, pl_orbpererr1=1e-8)
    c = SimpleNamespace(nasa=rows, eu=rows, org=rows, oec=rows, spearnet=rows, spearnet_uncoupled=rows.iloc[:0], tic=lambda n: 'N/A', ensure_org=lambda: None, exoclock=pd.DataFrame([exo]), exoclock_row=lambda n: exo)
    b = PriorBuilder(SIGNIFICANT, archive='nasa', catalog=c)
    b.build()
    assert b.t0 == pytest.approx(float(row.pl_tranmid)) and 'the error of ExoClock has grown' in b.ephemeris_note


def test_today_is_a_julian_date():
    import importlib
    from astropy.time import Time
    assert importlib.reload(es).today() == pytest.approx(Time.now().jd, abs=0.01)
