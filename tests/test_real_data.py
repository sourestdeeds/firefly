"""
Firefly checked against real data and the papers it is built on.

The fixtures are described in tests/fixtures/README.md. Where a paper's numbers are
used, the test says which paper and what was read; the numbers are as a summarising
fetch tool reported them from the arXiv text.

Part 1 runs Firefly's own code on the real files. Part 2 checks that the fixtures agree
with their papers and with the systematics the papers describe; those tests use only
astropy, pandas, scipy and batman, so they document the data (and are the base for
features still to be built) and do not test Firefly's code.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table
from astropy.time import Time

from firefly.analysis.alignment import fold_alignment, misaligned
from firefly.analysis.ephemeris import fit_midtime
from firefly.config import FitConfig
from firefly.curves import CurveSet
from firefly.missions import ExternalMission, FilterSet
from firefly.results import FitResults, read_asymmetric_errors
from firefly.retrieval import MultiRetrieval

FIX = Path(__file__).parent / 'fixtures'
OUT = FIX / 'transitfit_output'
HATP26 = str(FIX / 'hatp26b_spearnet_all_epochs_decimated.txt')

# ===========================================================================
# PART 1: Firefly's own code on real files
# ===========================================================================
# ---------------------------------------------------------------------------
# HAT-P-26 b: A-thano et al., AJ 166, 223 (arXiv:2303.03610)
# ---------------------------------------------------------------------------
# Table 2 (SPEARNET observations): date, epoch, filter. Filters are written as in the
# machine-readable table (primes dropped). Epoch 0 is the transit of 2010 April 18.
TABLE_2 = {(421, 'i'): '2015-03-05', (425, 'i'): '2015-03-22', (502, 'g'): '2016-02-11',
           (596, 'R'): '2017-03-15', (596, 'I'): '2017-03-15', (685, 'g'): '2018-03-27',
           (685, 'R'): '2018-03-27', (689, 'z'): '2018-04-13', (766, 'r'): '2019-03-05',
           (778, 'z'): '2019-04-25', (1029, 'R'): '2022-03-23', (1041, 'I'): '2022-05-13',
           (1045, 'R'): '2022-05-30'}
EPHEMERIS = (2455304.65211, 4.234503)       # Eq. 3: T0 (BJD_TDB) and P (d), from 33 TransitFit times
BANDS = {c: [400 + 100 * i, 500 + 100 * i] for i, c in enumerate('grizRI')}    # placeholders
# WASP-39 b JWST white-light curves and the mid-time of each from its own single-mode fit
JWST = {'jw01366-o001_t001_niriss_clear-gr700xd-substrip256': 2459787.556609,
        'jw08017-o002_t001_nirspec_f170lp-g235h-s1600a1-sub2048': 2461206.904887}
# each visit's mid-time from its own single-mode TransitFit 4.3.0 fit (NIRISS, G235H)

ENTRY = dict(path=HATP26, format='mrt', time_system='BJD_TDB', detrended=True,
             columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch',
                          filter='Filter'),
             filters=BANDS)


def run_for_hatp26(period):
    run = MultiRetrieval('HAT-P-26 b', FitConfig(mission='external', external_curves=[ENTRY]))
    run.t0, run.P, run.t14 = EPHEMERIS[0], period, 130.0     # t14: a round figure, only a margin here
    mission = ExternalMission('HAT-P-26 b', 'unused', [ENTRY])
    return run, mission


def spearnet_curves(tmp_path, run, mission):
    mission.exo_folder = str(tmp_path)
    curves = CurveSet(run.t0, run.P, run.t14, 0.25, 12)
    for idx, path in mission.presplit(FilterSet()):
        curves.add(path, idx, **{k: v for k, v in mission.curve_info(path).items()
                                 if k == 'source_epoch'})
    return curves


def test_the_curves_firefly_writes_are_the_papers_observing_log(tmp_path):
    """Table 2 of the paper (13 SPEARNET curves, their nights) tests Firefly's time handling."""
    run, mission = run_for_hatp26(EPHEMERIS[1])
    curves = spearnet_curves(tmp_path, run, mission)
    written = {}
    for path, _ in curves.curves:
        stem = Path(path).stem.split('_')[-2:]                  # <filter>_<epoch>
        d = pd.read_csv(path)
        written[(int(stem[1]), stem[0])] = Time(d.Time.min(), format='jd', scale='tdb').iso[:10]
    assert written == TABLE_2                                   # the same 13 (epoch, filter) on the same nights


def test_firefly_reads_all_13_curves_and_the_placement_check_agrees_with_the_paper(tmp_path, capsys):
    run, mission = run_for_hatp26(EPHEMERIS[1])
    curves = spearnet_curves(tmp_path, run, mission)
    assert len(curves) == 13 and len(curves.curves_per_filter()) == 6
    assert sorted({m['source_epoch'] for m in curves.meta.values()}) == \
        sorted({e for e, _ in TABLE_2})                       # 11 epochs, kept as the file gave them
    capsys.readouterr()
    run.check_placement(curves)
    assert 'Warning' not in capsys.readouterr().out          # every curve holds its predicted transit


def test_a_period_that_is_wrong_is_caught_by_the_placement_check(tmp_path, capsys):
    run, mission = run_for_hatp26(EPHEMERIS[1] + 0.01)       # 0.01 d x 1000 epochs = 10 d out
    curves = spearnet_curves(tmp_path, run, mission)
    capsys.readouterr()
    run.check_placement(curves)
    assert capsys.readouterr().out.count('Warning') >= 8


def test_folded_is_kept_for_the_real_spearnet_curves_and_replaced_for_the_two_jwst_visits(tmp_path):
    run, mission = run_for_hatp26(EPHEMERIS[1])
    curves = spearnet_curves(tmp_path, run, mission)
    run.choose_fitting_mode(curves)
    assert max(curves.curves_per_filter().values()) == 4 and run.fitting_mode() == 'folded'   # R has 4 curves
    jwst = MultiRetrieval('WASP-39 b', FitConfig(mission='jwst'))
    pair = CurveSet(2455342.97, 4.0552941, 168, 0.25, 12)
    for filter_idx, name in enumerate(JWST):
        pair.add(str(FIX / 'wasp39b_jwst' / f'{name}.csv'), filter_idx)
    jwst.choose_fitting_mode(pair)
    assert jwst.fitting_mode() == 'all'                         # one visit per filter: ADR 0010


# ---------------------------------------------------------------------------
# JWST white-light products as MAST serves them: three layouts and a bad detector
# ---------------------------------------------------------------------------
def whtlt(name):
    return Table.read(FIX / 'jwst_whtlt' / f'{name}_whtlt.ecsv', format='ascii.ecsv')


@pytest.mark.parametrize('name, column', [('niriss', 'whitelight_flux_order_1'),
                                          ('miri', 'whitelight_flux'),
                                          ('nircam', 'whitelight_flux')])
def test_the_single_detector_layouts_are_read(name, column):
    from firefly.missions.jwst import _read_whtlt
    table = whtlt(name)
    time, flux, detectors = _read_whtlt(table)
    assert detectors == []
    assert len(time) == len(flux) == 48
    np.testing.assert_array_equal(time, table['BJD_TDB'])      # MJD-style BJD_TDB, as served
    np.testing.assert_array_equal(flux, table[column])
    assert 5e4 < time.min() < 7e4                               # BJD_TDB minus 2400000.5, in 2022 to 2026


def test_the_two_detector_layout_sums_the_detectors():
    from firefly.missions.jwst import _read_whtlt
    table = whtlt('g235h')
    time, flux, detectors = _read_whtlt(table)
    assert detectors == []
    np.testing.assert_allclose(flux, table['whitelight_flux_NRS1'] + table['whitelight_flux_NRS2'])
    np.testing.assert_allclose(time, (table['BJD_TDB_NRS1'] + table['BJD_TDB_NRS2']) / 2)


def test_a_real_product_with_one_unusable_detector_gives_the_curve_of_the_other():
    from firefly.missions.jwst import _read_whtlt
    table = whtlt('g395h_nrs1_unusable')
    time, flux, detectors = _read_whtlt(table)
    assert detectors == ['NRS2'] and np.median(table['whitelight_flux_NRS1']) < 0
    np.testing.assert_array_equal(flux, table['whitelight_flux_NRS2'])
    np.testing.assert_array_equal(time, table['BJD_TDB_NRS2'])
    assert np.std(np.diff(flux)) / 2 ** .5 / np.median(flux) < 5e-3


def test_jwst_whitelight_writes_a_normalised_curve_in_jd(tmp_path, monkeypatch):
    from firefly.missions import jwst
    ecsv = str(FIX / 'jwst_whtlt' / 'niriss_whtlt.ecsv')
    monkeypatch.setattr(jwst.obs, 'query_criteria', lambda **k: 'observations')
    monkeypatch.setattr(jwst.obs, 'get_product_list',
                        lambda o: Table({'productFilename': ['x_whtlt.ecsv']}))
    monkeypatch.setattr(jwst.obs, 'download_products',
                        lambda p, download_dir: Table({'Local Path': [ecsv]}))
    path, detectors = jwst.jwst_whitelight('jw01366-o001', out_dir=str(tmp_path))
    assert detectors == []
    curve = pd.read_csv(path)
    assert list(curve.columns) == ['Time', 'Flux', 'Flux err'] and len(curve) == 48
    assert curve.Flux.median() == pytest.approx(1.0)
    assert 2.4e6 < curve.Time.min() < 2.5e6                     # JD, not MJD
    assert curve['Flux err'].iloc[0] > 0


# ---------------------------------------------------------------------------
# Real TransitFit 4.3.0 output files
# ---------------------------------------------------------------------------
def test_firefly_reads_a_real_jwst_curve_as_an_external_curve(tmp_path):
    name = next(iter(JWST))
    entry = dict(path=str(FIX / 'wasp39b_jwst' / f'{name}.csv'), format='csv',
                 time_system='BJD_TDB', columns={'error': 'Flux err'}, filter=[600, 2800])
    mission = ExternalMission('WASP-39 b', str(tmp_path), [entry])
    (idx, path), = list(mission.fetch(FilterSet()))
    assert len(pd.read_csv(path)) == 537


def folder(name):
    return str(OUT / name / 'output_parameters')


def test_the_alignment_check_reproduces_the_measured_gaps_on_the_real_files():
    bad = fold_alignment(folder('wasp39b_niriss_g235h_folded_archive_priors'))
    assert bad.t0_gap_s.round(0).tolist() == [226.0, -166.0]
    assert len(misaligned(bad, ['NIRISS', 'G235H'])) == 2
    joint = fold_alignment(folder('wasp39b_tess_niriss_joint'))
    assert joint.t0_gap_s.round(0).tolist() == [-14.0, 134.0]
    assert [m.split("'")[1] for m in misaligned(joint, ['TESS', 'NIRISS'])] == ['NIRISS']
    hatp26 = fold_alignment(folder('hatp26b_external_folded'))
    assert len(hatp26) == 6 and misaligned(hatp26, list('abcdef')) == []
    assert hatp26.t0_sigma.abs().max() < 1.7


def test_fit_results_and_asymmetric_errors_read_the_real_wasp39b_tess_files():
    results = FitResults(folder('wasp39b_tess_folded') + '/Complete_results.csv')
    assert results.P == pytest.approx(4.0552816, abs=2e-6)
    assert results.ar == pytest.approx(11.54, abs=0.01) and results.inc == pytest.approx(87.93, abs=0.01)
    assert results.rp == pytest.approx(0.1418, abs=2e-4)
    asym = results.asymmetric
    assert asym['a_rs_lower'] == pytest.approx(-0.30, abs=0.01)
    assert asym['a_rs_upper'] == pytest.approx(0.31, abs=0.01)
    assert asym['pl_orbper_lower'] < 0 < asym['pl_orbper_upper']
    assert abs(asym['a_rs_lower']) < results.arerr * 1.2        # close to the symmetric error


def test_a_ttv_fit_has_a_fixed_period_and_one_t0_per_epoch():
    path = folder('wasp43b_tess_ttv')
    results = FitResults(path + '/Complete_results.csv', fit_ttv=True)
    asym = read_asymmetric_errors(path + '/results_with_asymmetric_errors.csv')
    assert results.P == pytest.approx(0.8134742296, abs=1e-9) and results.Perr == 0.0      # fixed: no error
    assert results.t0 == pytest.approx(2455528.868306, abs=1e-6)                       # the first epoch's t0
    assert np.isnan(asym['pl_orbper_lower'])                    # P was fixed: no error to report
    assert asym['pl_tranmid_lower'] < 0 < asym['pl_tranmid_upper']
    table = pd.read_csv(path + '/Complete_results.csv')
    assert (table.Parameter == 't0').sum() == 14               # one per epoch

# ===========================================================================
# PART 2: the fixtures against the papers (these do not call Firefly's code)
# ===========================================================================
# ---------------------------------------------------------------------------
# HAT-P-26 b: Table 2 and Eq. 3 of A-thano et al., AJ 166, 223
# ---------------------------------------------------------------------------
@pytest.fixture(scope='module')
def hatp26_table():
    return Table.read(HATP26, format='ascii.mrt').to_pandas()



def test_the_papers_ephemeris_puts_a_transit_inside_every_spearnet_curve(hatp26_table):
    t0, period = EPHEMERIS
    for (epoch, band), g in hatp26_table.groupby(['Epoch', 'Filter']):
        predicted = t0 + epoch * period
        # a partial curve (epoch 1045 starts at the predicted mid-time) still contains it
        assert g.BJD.min() - 0.01 <= predicted <= g.BJD.max(), (epoch, band)


# ---------------------------------------------------------------------------
# WASP-43 b: A-thano et al., arXiv:2604.05907, linear ephemeris (Eq. 3)
# ---------------------------------------------------------------------------
PAPER_43 = (2457423.44976, 0.81347406)      # T0 (BJD_TDB), P (d), +/- 3e-5 and 1e-8


@pytest.fixture(scope='module')
def wasp43():
    table = pd.read_csv(FIX / 'wasp43b_tess' / 'expected_tmid.csv')
    return [(r, pd.read_csv(FIX / 'wasp43b_tess' / r.file)) for r in table.itertuples()]


def test_our_fitted_mid_times_agree_with_the_papers_linear_ephemeris(wasp43):
    t0, period = PAPER_43
    for row, _ in wasp43:
        n = round((row.tmid_fitted - t0) / period)
        omc = (row.tmid_fitted - (t0 + n * period)) * 86400
        # the paper's own linear fit has a reduced chi-squared of 18.8, so its residuals
        # are several sigma too: 2 minutes is the bound, the four measured are 1 to 51 s
        assert abs(omc) < 120, (row.file, omc)


def test_the_data_alone_find_the_transit_where_the_papers_ephemeris_says(wasp43):
    """Start from the paper's prediction (not from our fit) and let a fixed transit shape
    slide to the data; measured: 0, -17, 0 and +35 s from the prediction."""
    t0, period = PAPER_43
    for row, curve in wasp43:
        predicted = t0 + round((row.tmid_fitted - t0) / period) * period
        fit = fit_midtime(curve.Time.values, curve.Flux.values, curve.Flux_err.values, predicted,
                          69.552, period, 0.1573, 4.86, 82.25)
        assert abs(fit.time - predicted) * 86400 < 90, row.file
        assert abs(fit.time - row.tmid_fitted) * 86400 < 90, row.file    # and our fit: -23 to +10 s


def test_each_curve_holds_its_fitted_mid_time_and_is_in_bjd_tdb(wasp43):
    for row, curve in wasp43:
        assert curve.Time.min() < row.tmid_fitted < curve.Time.max()
        assert 2.4e6 < curve.Time.min() < 2.5e6


# ---------------------------------------------------------------------------
# WASP-39 b JWST: two white-light curves 350 orbits (about 1,400 days) apart (ADR 0010)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize('name', JWST)
def test_a_jwst_curve_holds_its_transit_at_the_expected_depth(name):
    curve = pd.read_csv(FIX / 'wasp39b_jwst' / f'{name}.csv')
    t0 = JWST[name]
    assert curve.Time.min() < t0 < curve.Time.max()
    inside = curve[abs(curve.Time - t0) < 0.01].Flux.median()
    outside = curve[abs(curve.Time - t0) > 0.1].Flux.median()
    # Rp/R* of 0.145 gives 2.1% before limb darkening; measured 2.24% in both
    assert 0.020 < 1 - inside / outside < 0.024


def test_the_two_visits_are_a_whole_number_of_orbits_apart_at_the_period_they_imply():
    """Arithmetic on the fitted mid-times: documentation of the finding behind ADR 0010."""
    t1, t2 = JWST.values()
    orbits = round((t2 - t1) / 4.0552808)
    assert orbits == 350
    implied = (t2 - t1) / orbits
    # NASA's period (4.0552941 +/- 3.4e-6) is 4 sigma from what the data imply, the other
    # archives' 4.055259 is 6 sigma on the other side; the TESS fit gave 4.055282
    assert implied == pytest.approx(4.0552808, abs=2e-7)
    assert abs(implied - 4.0552941) > 3 * 3.4e-6


# ---------------------------------------------------------------------------
# HST WFC3: the systematics model of Hayes et al., arXiv:2103.12139, Sec. 3.4 (Eq. 29)
# ---------------------------------------------------------------------------
@pytest.fixture(scope='module')
def wfc3():
    return pd.read_csv(FIX / 'wfc3_visit' / 'wasp43b_iccz30_white.csv')


def orbit_index(time):
    gaps = np.diff(time) > 2 * np.median(np.diff(time))      # as in upstream TransitFit's hst.py
    return np.concatenate([[0], np.cumsum(gaps)])


def test_the_wfc3_visit_has_the_structure_the_paper_describes(wfc3):
    assert len(wfc3) == 75 and 2.4e6 < wfc3.Time.min() < 2.5e6
    assert Time(wfc3.Time.min(), format='jd', scale='tdb').iso[:4] == '2013'
    orbits = orbit_index(wfc3.Time.values)
    assert orbits.max() + 1 == 4                              # four HST orbits
    assert set(wfc3.ScanDirection) == {-1, 1}
    assert abs((wfc3.ScanDirection == 1).sum() - (wfc3.ScanDirection == -1).sum()) <= 5
    # forward and reverse scans differ by a fraction of a percent (the paper's S term)
    ratio = wfc3[wfc3.ScanDirection == -1].Flux.median() / wfc3[wfc3.ScanDirection == 1].Flux.median()
    assert 0.001 < abs(ratio - 1) < 0.006


def test_eq_29_removes_the_ramps_from_the_out_of_transit_data(wfc3):
    """F_sys = (S + v1 t_visit + v2 t_visit^2)(1 - exp(-a t_orb - b)), fitted to the points
    outside the transit and after the first orbit (which the paper drops)."""
    from scipy.optimize import least_squares
    t, f = wfc3.Time.values, wfc3.Flux.values / wfc3.Flux.median()
    orbit = orbit_index(t)
    t_visit = t - t[0]
    t_orb = t - np.array([t[orbit == k].min() for k in orbit])
    first_of_orbit = t_orb == 0
    t0, period = PAPER_43
    predicted = t0 + round((t.mean() - t0) / period) * period
    in_transit = np.abs(t - predicted) < 0.5 * 69 / 1440 + 0.01     # t14 about 69 min, plus a margin
    keep = (orbit >= 1) & ~in_transit & ~first_of_orbit
    def model(q):
        s, v1, v2, a, b = q
        S = np.where(wfc3.ScanDirection.values == -1, s, 1.0)
        return (S + v1 * t_visit + v2 * t_visit ** 2) * (1 - np.exp(-a * t_orb - b))
    fit = least_squares(lambda q: (model(q) - f)[keep], [1.0, 0.0, 0.0, 20.0, 0.0])
    before = np.std(f[keep] / np.median(f[keep]))
    after = np.std((model(fit.x) - f)[keep])
    assert in_transit.sum() == 19 and keep.sum() == 36
    assert after < before / 5                                 # measured: 0.00109 to 0.00011, a factor of 9.7
    assert 1.001 < fit.x[0] < 1.004                            # reverse scans read about 0.2% higher, as in the data (measured 1.0022)


def test_iraclis_times_are_the_barycentric_tdb_of_the_middle_of_each_exposure():
    """ADR 0012, review action 1a (2026-12-07). The times of the real WFC3 visit (iccz30, Iraclis 1.5.4)
    against an independent conversion of the MAST header times with astropy: EXPSTART and EXPEND are
    MJD in UTC, the middle of the exposure is moved to TDB and the barycentric light-travel time of the
    target (RA_TARG, DEC_TARG) added, from the geocentre. Measured: 0.00 s with a spread of 0.000 s over
    the 75 exposures; the start of the exposure would differ by +51.6 s and the end by -51.6 s."""
    import astropy.units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    headers = pd.read_csv(FIX / 'wfc3_visit' / 'wasp43b_iccz30_headers.csv')
    iraclis = pd.read_csv(FIX / 'wfc3_visit' / 'wasp43b_iccz30_white.csv').Time.values
    star = SkyCoord(headers.RA_TARG[0] * u.deg, headers.DEC_TARG[0] * u.deg)
    geocentre = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)

    def bjd_tdb(mjd_utc):
        t = Time(mjd_utc, format='mjd', scale='utc', location=geocentre)
        return t.tdb.jd + t.light_travel_time(star, kind='barycentric',
                                              ephemeris='builtin').to(u.d).value
    assert len(iraclis) == len(headers) == 75
    mid = (headers.EXPSTART + headers.EXPEND) / 2
    assert np.abs(np.sort(iraclis) - bjd_tdb(mid.values)).max() * 86400 < 1.0
    # and the convention is told apart: the exposure start would be 51.6 s off
    start = np.sort(iraclis) - bjd_tdb(headers.EXPSTART.values)
    assert 50 < start.mean() * 86400 < 53
