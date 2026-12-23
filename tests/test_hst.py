"""
The WFC3 systematics model of ADR 0011, on synthetic data and on the real visit
(tests/fixtures/wfc3_visit, WASP-43 b, programme 13467 visit iccz30, reduced with Iraclis).
"""
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly.missions.hst_systematics import (Wfc3Systematics, WFC3_SHARING, coefficients, orbit_index, usable,
                         visit_structure)

FIX = Path(__file__).parent / 'fixtures' / 'wfc3_visit'


def visit(n_orbits=4, per_orbit=18, step=0.0016, gap=0.035, start=2456605.76):
    """Exposures every 2.3 minutes in orbits of 18, separated by 50 minutes of occultation."""
    t = []
    for k in range(n_orbits):
        t += list(start + k * (per_orbit * step + gap) + step * np.arange(per_orbit))
    return np.array(t)


def test_orbits_are_split_at_the_gaps():
    assert list(np.bincount(orbit_index(visit()))) == [18] * 4
    assert list(orbit_index([5.0])) == [0] and len(orbit_index([])) == 0


def test_the_first_orbit_and_the_first_exposure_of_each_orbit_are_dropped():
    keep = usable(visit())
    assert keep.sum() == 3 * 17 and not keep[:18].any()
    assert not keep[18] and keep[19]


def test_a_one_orbit_visit_keeps_nothing():
    assert usable(visit(n_orbits=1)).sum() == 0


TRUTH = dict(s=1.002, v1=0.003, v2=-0.01, a=270., b=6.3)


def systematics(t, scan, **kw):
    sys_ = Wfc3Systematics()
    p = {**TRUTH, **kw}
    t_visit, t_orb, _ = visit_structure(t)
    return sys_.systematics(t_visit, t_orb, scan, **p)


def test_the_mapping_covers_the_fitted_values_and_stays_positive():
    assert coefficients((0, 0.003, -0.01, 270 / 500 - 1, 6.3 / 10 - 1)) == \
        pytest.approx((1.0, 0.003, -0.01, 270., 6.3))
    lo, hi = coefficients((-1, -1, -1, -1, -1)), coefficients((1, 1, 1, 1, 1))
    assert lo[3] == 0 and lo[4] == 0 and hi[3] == 1000 and hi[4] == 20
    assert lo[0] == pytest.approx(0.9) and hi[0] == pytest.approx(1.1)


def test_the_model_is_eq_29():
    t = visit()
    scan = np.where(np.arange(len(t)) % 2 == 0, 1, -1)
    orbit = orbit_index(t)
    for k, S in ((40, 1.0), (41, 1.002)):         # forward, then reverse
        t_orb = t[k] - t[orbit == orbit[k]].min()
        t_visit = t[k] - t[0]
        expected = (S + 0.003 * t_visit - 0.01 * t_visit ** 2) * (1 - np.exp(-270 * t_orb - 6.3))
        assert scan[k] == (1 if S == 1.0 else -1)
        assert systematics(t, scan)[k] == pytest.approx(expected)


def lightcurve(t, flux):
    return SimpleNamespace(times=t, flux=flux)


def to_q(s, v1, v2, a, b):
    return ((s - 1) / 0.1, v1, v2, a / 500 - 1, b / 10 - 1)


def test_calling_it_divides_the_systematics_out_of_the_trimmed_curve():
    t = visit()
    scan = np.where(np.arange(len(t)) % 2 == 0, 1, -1)
    sys_ = Wfc3Systematics()
    keep = sys_.add(t, scan)
    flux = 0.98 * systematics(t, scan)       # a constant "transit" depth
    out = sys_(lightcurve(t[keep], flux[keep]), *to_q(*TRUTH.values()), 2456600.0, 0.8)
    assert np.allclose(out, 0.98)
    assert len(out) == 3 * 17


def test_the_orbit_structure_comes_from_the_whole_visit_not_the_surviving_points():
    """Dropping the exposure that starts an orbit must not move that orbit's t_orb."""
    t = visit()
    sys_ = Wfc3Systematics()
    keep = sys_.add(t, np.ones(len(t)))
    kept = np.flatnonzero(keep)
    thin = kept[kept != 20]            # a later orbit loses another exposure
    flux = 0.98 * systematics(t, np.ones(len(t)))
    out = sys_(lightcurve(t[thin], flux[thin]), *to_q(*TRUTH.values()), 0., 1.)
    assert np.allclose(out, 0.98)


def test_an_unknown_time_raises_instead_of_guessing():
    t = visit()
    sys_ = Wfc3Systematics()
    sys_.add(t, np.ones(len(t)))
    with pytest.raises(ValueError, match='were not recorded'):
        sys_.lookup(t[:5] + 0.0004)
    with pytest.raises(ValueError, match='no visits'):
        Wfc3Systematics().lookup(t)


def test_scan_values_lengths_and_order_are_checked():
    with pytest.raises(ValueError, match='1 \\(forward\\) or -1'):
        Wfc3Systematics().add([1.0, 2.0], [1, 0])
    with pytest.raises(ValueError, match='same length'):
        Wfc3Systematics().add([1.0, 2.0], [1])
    with pytest.raises(ValueError, match='increasing'):
        Wfc3Systematics().add([2.0, 1.0], [1, 1])


def test_two_visits_are_looked_up_each_by_its_own_times():
    a, b = visit(start=2456605.76), visit(start=2456700.1)
    sys_ = Wfc3Systematics()
    sys_.add(b, -np.ones(len(b)))      # added out of order on purpose
    sys_.add(a, np.ones(len(a)))
    assert (sys_.lookup(a)[0] == 1).all() and (sys_.lookup(b)[0] == -1).all()
    one = Wfc3Systematics()
    one.add(a[:1], [1])
    assert one.lookup(a[:1])[0][0] == 1


def test_it_pickles_with_its_table():
    t = visit()
    sys_ = Wfc3Systematics()
    sys_.add(t, np.ones(len(t)))
    again = pickle.loads(pickle.dumps(sys_))
    assert (again.lookup(t)[0] == 1).all()


def test_the_signature_is_what_transitfit_counts_coefficients_from():
    """TransitFit takes the arguments without defaults, less lightcurve, t0 and P."""
    from transitfit.detrender import DetrendingFunction
    f = DetrendingFunction(Wfc3Systematics(), 'custom')
    assert f.n_required_args - 1 == 5 == len(WFC3_SHARING[0])


def test_the_real_visits_coefficients_fit_inside_the_limits_and_the_ramps_go():
    from scipy.optimize import least_squares
    w = pd.read_csv(FIX / 'wasp43b_iccz30_white.csv')
    t, f = w.Time.values, (w.Flux / w.Flux.median()).values
    scan = w.ScanDirection.values
    sys_ = Wfc3Systematics()
    keep = sys_.add(t, scan)
    t_visit, t_orb, _ = visit_structure(t)
    # transit points are excluded by the same 69 minute window the fixture test uses
    predicted = 2457423.44976 + round((t.mean() - 2457423.44976) / 0.81347406) * 0.81347406
    out = keep & (np.abs(t - predicted) > 0.5 * 69 / 1440 + 0.01)

    def model(q):
        return q[5] * sys_.systematics(t_visit, t_orb, scan, *coefficients(q[:5]))
    fit = least_squares(lambda q: (model(q) - f)[out], [0, 0, 0, -0.9, -0.9, 1.0],
                        bounds=([-1] * 5 + [0.5], [1] * 5 + [1.5]))
    assert fit.success and (np.abs(fit.x[:5]) < 0.999).all()      # none pinned at a limit
    assert np.std((f / model(fit.x))[out]) < np.std(f[out]) / 4   # measured: about 9 times less


@pytest.mark.slow
@pytest.mark.parametrize('mode, n_visits', [('folded', 3)])
def test_transitfit_fits_injected_visits_each_with_its_own_coefficients(
        tmp_path, monkeypatch, mode, n_visits):
    """A real run_retrieval with the (models, limits) pair that MultiRetrieval builds from
    the 'wfc3' model, on synthetic visits with different ramps, with two processes (so the
    callable is pickled for the workers). Checks the plumbing: the shared pair of limits
    is accepted, each visit gets its own five coefficients, and the transit depth is recovered. Plotting is on, as Firefly runs it: TransitFit's
    plots evaluate the model, so a time the table lacks would crash there. 'folded' with three visits is what ADR 0010
    leaves a filter with three curves to do, and takes TransitFit's per-filter route."""
    batman = pytest.importorskip('batman')
    from transitfit import run_retrieval
    monkeypatch.chdir(tmp_path)
    P, rp, a_rstar, inc = 0.81347406, 0.158, 4.87, 82.3
    t0 = 2456606.0
    truths = [dict(s=1.002, v1=0.003, v2=-0.01, a=270., b=6.3),
              dict(s=0.998, v1=-0.004, v2=0.01, a=150., b=5.0),
              dict(s=1.001, v1=0.002, v2=-0.005, a=400., b=7.0)][:n_visits]
    rng = np.random.default_rng(3)
    sys_ = Wfc3Systematics()
    rows = []
    for i, truth in enumerate(truths):
        t = visit(start=t0 + i * P - 0.141)     # the transit sits on the third orbit, as in iccz30
        scan = np.where(np.arange(len(t)) % 2 == 0, 1, -1)
        m = batman.TransitParams()
        m.t0, m.per, m.rp, m.a, m.inc = t0 + i * P, P, rp, a_rstar, inc
        m.ecc, m.w, m.u, m.limb_dark = 0, 90, [0.3, 0.2], 'quadratic'
        flux = batman.TransitModel(m, t).light_curve(m) * systematics(t, scan, **truth)
        flux = flux + rng.normal(0, 3e-4, len(t))
        keep = sys_.add(t, scan)
        path = tmp_path / f'visit{i}.csv'
        pd.DataFrame({'Time': t[keep], 'Flux': flux[keep], 'Flux_err': 3e-4}
                     ).to_csv(path, index=False)
        rows.append([str(path), 0, 0, i, 1])
    pd.DataFrame(rows, columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']
                 ).to_csv('data.csv', index=False)
    pd.DataFrame([
        ['P', 'fixed', P, '', ''],
        ['t0', 'gaussian', t0, 3e-3, ''],
        ['a', 'gaussian', a_rstar / 215.032, 0.1 * a_rstar / 215.032, ''],
        ['inc', 'gaussian', inc, 2.0, ''],
        ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''],
        ['rp', 'uniform', 0.05, 0.25, 0]],
        columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']
    ).to_csv('priors.csv', index=False)
    pd.DataFrame([[0, 1135, 1158]], columns=['filter_idx', 'low_wl', 'high_wl']
                 ).to_csv('filters.csv', index=False)
    run_retrieval(
        'data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01),
        fitting_mode=mode, ld_fit_method='independent',
        detrending_list=[['nth order', 1], ['custom', sys_, *WFC3_SHARING]],
        detrending_limits=[[-1, 1], [-1, 1]], normalise=True, detrend=True,
        error_scaling=True, error_scaling_limits=[1e-7, 1e-2],
        nlive=300, walks=25, slices=5, dynesty_sample='rslice', n_procs=2,
        results_output_folder='out', final_lightcurve_folder='curves',
        plot_folder='plots', plot=True)
    # folded: the detrending is fitted in the per-filter run, not in the folded one
    r = pd.read_csv('out/filter_0_parameters/filter_0_summary.csv' if mode == 'folded'
                    else 'out/Complete_results.csv')
    d = r[r.Parameter.str.match(r'^d\d')]
    assert sorted(set(d.Epoch.astype(int))) == list(range(n_visits))   # a set for each visit
    assert len(d) == 5 * n_visits                                      # five each, none shared
    final = pd.read_csv('out/Complete_results.csv')
    depth = float(final[final.Parameter == 'rp/r*'].Best.iloc[0])
    error = float(final[final.Parameter == 'rp/r*'].Error.iloc[0])
    # This noise draw reads low: 0.1508 with an error of 0.0035, scattering by 0.0012 from run to run (ten runs), so a fixed 0.01 failed now and then. Twelve
    # other draws average 0.1568, -0.27 +- 0.29 of their errors from the 0.158 put in: the model is not biased (2026-12-22)
    assert abs(depth - rp) < 4 * error and error < 0.008
    q = {int(e): [float(g[g.Parameter == f'd{k}_1'].Best.iloc[0]) for k in range(5)]
         for e, g in d.assign(Epoch=d.Epoch.astype(int)).groupby('Epoch')}
    # the visits' ramps differ: the rates a are 270, 150 and 400 per day
    assert coefficients(q[0])[3] > coefficients(q[1])[3]


# --- the HST mission ----------------------------------------------------------------------

def fake_reduction(tmp_path, monkeypatch, visits=(0,), scan=None, short=False, repeat=1):
    """Stand in for MAST and Iraclis: a cache folder holding the real iccz30 visit once per visit (a later visit is the
    same data one period on, which keeps each visit whole and the times increasing), as reduce_visits would leave it.
    Returns the folder. `short` keeps only the first orbit of each visit and `repeat` joins that many copies
    of the visit end to end (a longer visit, as a phase curve is)."""
    import json

    from firefly.missions import hst
    w = pd.read_csv(FIX / 'wasp43b_iccz30_white.csv')
    if short:
        w = w[orbit_index(w.Time.values) == 0]
    if repeat > 1:
        span = w.Time.max() - w.Time.min() + 0.05
        w = pd.concat([w.assign(Time=w.Time + k * span) for k in range(repeat)], ignore_index=True)
    folder = tmp_path / 'cache'
    folder.mkdir(exist_ok=True)
    names = []
    for v in visits:
        part = w.assign(Time=w.Time + v * 0.81347406)
        if scan is not None:
            part['ScanDirection'] = scan
        part.to_csv(folder / f'v{v}.csv', index=False)
        (folder / f'v{v}.json').write_text(json.dumps(dict(lower=11350., upper=11580.)))
        names.append(f'v{v}')
    monkeypatch.setattr(hst, 'reduce_visits', lambda *a, **k: ('WASP-43 b', str(folder), names, []))
    monkeypatch.setattr(hst, 'iraclis_version', lambda: '1.5.4')
    return folder


def reader(tmp_path, monkeypatch, **kw):
    from firefly.missions import FilterSet, HstMission
    fake_reduction(tmp_path, monkeypatch, **kw)
    m = HstMission('WASP-43 b', str(tmp_path / 'run'))
    return m, list(m.presplit(FilterSet()))


def test_each_visit_is_trimmed_and_its_scan_recorded(tmp_path, monkeypatch, capsys):
    m, curves = reader(tmp_path, monkeypatch, visits=(0, 1, 2))
    assert len(curves) == 3
    w = pd.read_csv(FIX / 'wasp43b_iccz30_white.csv')
    keep = usable(w.Time.values)
    for _, path in curves:
        d = pd.read_csv(path)
        assert len(d) == keep.sum() and keep.sum() < 75 - 18          # the first orbit is gone
        assert list(d.columns) == ['Time', 'Flux', 'Flux_err']
        assert m.curve_info(path)['detrending'] == 'wfc3'
        scan, _, t_orb = m.wfc3.lookup(d.Time.values)                  # looked up from the table
        assert set(scan) <= {1, -1} and (t_orb > 0).all()
    assert f'({(~keep).sum()} dropped: the first orbit' in capsys.readouterr().out


def test_the_mission_is_presplit_only_untimed_and_one_filter(tmp_path, monkeypatch):
    """ADR 0032: a visit is never cut, never timed, and all visits share the white-light band."""
    from firefly.missions import FilterSet, HstMission
    fake_reduction(tmp_path, monkeypatch, visits=(0, 1))
    m, filters = HstMission('WASP-43 b', str(tmp_path / 'run')), FilterSet()
    assert list(m.fetch(filters)) == [] and not filters.rows         # nothing to cut
    curves = list(m.presplit(filters))
    assert [i for i, _ in curves] == [0, 0] and filters.rows == [[0, 1135., 1158.]]
    assert filters.labels == ['HST WFC3 G141 (1135-1158 nm)'] and filters.owners == [m]
    assert m.timed is False and [m.curve_info(p)['source_epoch'] for _, p in curves] == [0, 1]
    import json
    settings = json.loads((tmp_path / 'run' / 'hst_settings.json').read_text())
    assert settings['visits'] == ['v0', 'v1'] and settings['iraclis'] == '1.5.4'


def test_the_trimmed_curve_is_corrected_by_the_model_the_reader_built(tmp_path, monkeypatch):
    m, curves = reader(tmp_path, monkeypatch)
    d = pd.read_csv(curves[0][1])
    model, limits = m.extra_detrending['wfc3']
    assert model[0] == 'custom' and model[1] is m.wfc3 and limits == [-1, 1]
    out = model[1](lightcurve(d.Time.values, d.Flux.values), 0, 0, 0, -0.46, -0.37, 0, 1)
    assert np.isfinite(out).all() and not np.allclose(out, d.Flux.values)


def test_a_bad_scan_value_or_a_visit_of_one_orbit_is_refused(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match=r'HST visit v0: scan directions must be 1'):
        reader(tmp_path, monkeypatch, scan=0)
    with pytest.raises(ValueError, match='at least two orbits'):
        reader(tmp_path, monkeypatch, short=True)


def test_a_visit_of_more_than_five_orbits_is_warned_about_not_refused(tmp_path, monkeypatch, capsys):
    """ADR 0032: the automatic choice leaves it out (test_hst_reduction); a visit the user names is used, with a warning."""
    m, curves = reader(tmp_path, monkeypatch, repeat=2)
    assert len(curves) == 1
    out = ' '.join(capsys.readouterr().out.split())
    assert 'HST visit v0 has 8 orbits' in out and 'only tested on visits with four' in out
    reader(tmp_path, monkeypatch, repeat=1)
    assert 'orbits: Eq. 29' not in capsys.readouterr().out


def test_an_external_entry_with_systematics_is_refused_and_points_to_the_mission(tmp_path):
    from firefly.missions import ExternalMission
    path = tmp_path / 'x.csv'
    pd.DataFrame({'Time': [2456000.], 'Flux': [1.], 'Flux err': [1e-3]}).to_csv(path, index=False)
    entry = dict(path=str(path), format='csv', time_system='BJD_TDB', filter=[1135, 1158])
    ExternalMission('WASP-43 b', 'run', [entry])                   # the same entry without it is fine
    with pytest.raises(ValueError, match="mission='hst'"):
        ExternalMission('WASP-43 b', 'run', [{**entry, 'systematics': 'wfc3'}])


def test_hst_is_registered_after_jwst_and_before_external():
    """The order is the order of the filters, so an existing run keeps its indices."""
    from firefly.missions import MISSIONS
    order = list(MISSIONS)
    assert order[:3] == ['tess', 'jwst', 'hst'] and order[-1] == 'external'      # the new missions sit between HST and external


@pytest.mark.parametrize('missions, multiplier', [('hst', 10.), (['tess', 'hst'], 10.), (['jwst', 'hst'], 10.),
                                                  (['tess', 'jwst'], 10.), ('tess', None)])
def test_hst_inflates_the_limb_darkening_uncertainty_as_the_paper_does(missions, multiplier):
    """ADR 0014, now a property of the mission and not a match on an external entry's key."""
    from firefly.config import FitConfig
    cfg = FitConfig(mission=missions)
    cfg.resolve()
    assert cfg.ldtk_uncertainty_multiplier == multiplier
    assert not hasattr(cfg, 'has_wfc3')


def test_the_external_mission_alone_does_not_inflate_it(tmp_path):
    from firefly.config import FitConfig
    path = tmp_path / 'x.csv'
    pd.DataFrame({'Time': [2456000.], 'Flux': [1.], 'Flux err': [1e-3]}).to_csv(path, index=False)
    cfg = FitConfig(mission=['tess', 'external'], external_curves=[
        dict(path=str(path), format='csv', time_system='BJD_TDB', filter=[1135, 1158])])
    cfg.resolve()
    assert cfg.ldtk_uncertainty_multiplier == 1.


def drift_run(tmp_path, monkeypatch, with_wfc3, sigma_P):
    """A MultiRetrieval with two curves 3000 epochs apart (about 6.7 years at P = 0.81 d)."""
    from types import SimpleNamespace

    from firefly.config import FitConfig
    from firefly.retrieval import MultiRetrieval
    monkeypatch.chdir(tmp_path)
    # the archive's period prior alone is under test, so the data ephemeris is off
    run = MultiRetrieval('WASP-43 b', FitConfig(mission='hst' if with_wfc3 else 'tess', data_ephemeris=False))
    run.t0, run.P, run.t14 = 2455000.0, 0.8134, 130.0
    paths = []
    for k, epoch in enumerate((0, 3000)):
        path = tmp_path / f'c{k}.csv'
        pd.DataFrame({'Time': run.t0 + epoch * run.P + np.linspace(-0.05, 0.05, 5)}).to_csv(path)
        paths.append(str(path))
    monkeypatch.setattr(run, '_constrain_period', lambda pr: sigma_P)
    pr = pd.DataFrame([['t0', 'gaussian', 0., 1e-3, '']],
                      columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter'])
    return run, SimpleNamespace(paths=paths), pr


@pytest.mark.parametrize('sigma_P, warns', [(2e-5, True), (1e-5, False)])
def test_a_period_prior_that_can_move_a_visit_by_a_quarter_transit_is_warned_about(
        tmp_path, monkeypatch, capsys, sigma_P, warns):
    run, curves, pr = drift_run(tmp_path, monkeypatch, True, sigma_P)
    run.centre_ephemeris(pr, curves)
    out = ' '.join(capsys.readouterr().out.split())      # rich wraps the line
    assert ('is wide enough to move the furthest transit (1500 epochs from t0) by up to' in out) is warns
    if warns:
        assert '43 minutes' in out and 'transit duration of 130 minutes' in out


def test_the_warning_is_not_printed_for_a_tess_only_fit(tmp_path, monkeypatch, capsys):
    run, curves, pr = drift_run(tmp_path, monkeypatch, False, 2e-5)
    run.centre_ephemeris(pr, curves)
    assert 'lets the furthest curve' not in capsys.readouterr().out


def test_the_run_gives_transitfit_the_custom_model_with_its_shared_limits(tmp_path, monkeypatch):
    from firefly.config import FitConfig
    from firefly.missions import FilterSet, HstMission
    from firefly.retrieval import MultiRetrieval
    monkeypatch.chdir(tmp_path)
    fake_reduction(tmp_path, monkeypatch, visits=(0, 1, 2))
    cfg = FitConfig(mission='hst')
    run = MultiRetrieval('WASP-43 b', cfg)
    run.config.resolve()
    m = HstMission.from_config('WASP-43 b', str(tmp_path / 'run'), cfg)
    for _, path in m.presplit(FilterSet()):
        assert run.curve_info(m, path)['detrending'] == 1 and run.curve_info(m, path)['timed'] is False
    models, limits = run.detrending_models()
    assert models[1][:1] == ['custom'] and models[1][2:] == WFC3_SHARING
    assert limits == [[-1, 1], [-1, 1]]
    pickle.dumps(models[1][1])                              # what the worker processes need


def test_the_pipeline_keeps_every_time_findable_and_marks_each_visit(tmp_path, monkeypatch):
    """prepare_curves median-normalises and rewrites each csv, and the data-paths file is
    what TransitFit reads. The model it is given must be the one the reader filled."""
    from firefly.config import FitConfig
    from firefly.retrieval import MultiRetrieval
    monkeypatch.chdir(tmp_path)
    fake_reduction(tmp_path, monkeypatch, visits=(0, 1, 2))
    run = MultiRetrieval('WASP-43 b', FitConfig(mission='hst'))
    run.config.resolve()
    run.t0, run.P, run.t14 = 2457423.44976, 0.81347406, 69.0
    curves, rows, labels, owners = run.prepare_curves()
    assert len(curves) == 3 and len(labels) == 1
    paths = tmp_path / 'data_paths.csv'
    curves.write_data_paths(str(paths))
    table = pd.read_csv(paths)
    assert list(table.Detrending) == [1, 1, 1] and sorted(table.Epochs) == [0, 1, 2]
    models, _ = run.detrending_models()
    model = models[1][1]
    for path in table.Path:
        d = pd.read_csv(path)
        assert abs(d.Flux.median() - 1) < 1e-9                   # normalised, so rewritten
        model.lookup(d.Time.values)                              # and every time is still known


@pytest.mark.slow
def test_transitfit_fits_wfc3_visits_beside_polynomial_and_detrended_curves(tmp_path, monkeypatch):
    """ADR 0014: the three kinds of detrending a joint fit has, in one real run_retrieval with
    the models and limits MultiRetrieval builds: two WFC3 visits (the custom model, one set of
    five coefficients each), two curves with a linear trend (nth order, one set each) and one
    already detrended curve (off), each in a filter of its own with its own depth."""
    batman = pytest.importorskip('batman')
    from transitfit import run_retrieval
    monkeypatch.chdir(tmp_path)
    P, a_rstar, inc, t0 = 0.81347406, 4.87, 82.3, 2456606.0
    depths = {0: 0.158, 1: 0.12, 2: 0.09}
    rng = np.random.default_rng(5)
    sys_ = Wfc3Systematics()
    rows, trends = [], [(0.004, -0.002), (-0.003, 0.001)]

    def transit(t, rp, centre):
        m = batman.TransitParams()
        m.t0, m.per, m.rp, m.a, m.inc = centre, P, rp, a_rstar, inc
        m.ecc, m.w, m.u, m.limb_dark = 0, 90, [0.3, 0.2], 'quadratic'
        return batman.TransitModel(m, t).light_curve(m)

    def write(name, t, flux, err):
        path = tmp_path / f'{name}.csv'
        pd.DataFrame({'Time': t, 'Flux': flux, 'Flux_err': err}).to_csv(path, index=False)
        return str(path)

    epoch = 0
    for i, truth in enumerate([dict(s=1.002, v1=0.003, v2=-0.01, a=270., b=6.3),
                               dict(s=0.998, v1=-0.004, v2=0.01, a=150., b=5.0)]):
        t = visit(start=t0 + i * P - 0.141)
        scan = np.where(np.arange(len(t)) % 2 == 0, 1, -1)
        flux = transit(t, depths[0], t0 + i * P) * systematics(t, scan, **truth)
        keep = sys_.add(t, scan)
        rows.append([write(f'hst{i}', t[keep], (flux + rng.normal(0, 3e-4, len(t)))[keep], 3e-4),
                     0, 0, epoch, 2])
        epoch += 1
    for i, (c1, c2) in enumerate(trends):
        t = t0 + (3 + i) * P + np.linspace(-0.1, 0.1, 150)
        x = t - t.mean()
        flux = transit(t, depths[1], t0 + (3 + i) * P) * (1 + c1 * x + c2 * x ** 2)
        rows.append([write(f'poly{i}', t, flux + rng.normal(0, 3e-4, len(t)), 3e-4),
                     0, 1, epoch, 0])
        epoch += 1
    t = t0 + 5 * P + np.linspace(-0.1, 0.1, 150)
    rows.append([write('flat', t, transit(t, depths[2], t0 + 5 * P) + rng.normal(0, 3e-4, 150),
                       3e-4), 0, 2, epoch, 1])
    pd.DataFrame(rows, columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']
                 ).to_csv('data.csv', index=False)
    pd.DataFrame([
        ['P', 'fixed', P, '', ''], ['t0', 'gaussian', t0, 3e-3, ''],
        ['a', 'gaussian', a_rstar / 215.032, 0.1 * a_rstar / 215.032, ''],
        ['inc', 'gaussian', inc, 2.0, ''], ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''],
        *[['rp', 'uniform', 0.03, 0.25, f] for f in range(3)]],
        columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']
    ).to_csv('priors.csv', index=False)
    pd.DataFrame([[0, 1135, 1158], [1, 600, 700], [2, 800, 900]],
                 columns=['filter_idx', 'low_wl', 'high_wl']).to_csv('filters.csv', index=False)
    run_retrieval(
        'data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01),
        fitting_mode='all', ld_fit_method='independent',
        detrending_list=[['nth order', 2], ['off'], ['custom', sys_, *WFC3_SHARING]],
        detrending_limits=[[-1, 1], [-1, 1], [-1, 1]], normalise=True, detrend=True,
        error_scaling=True, error_scaling_limits=[1e-7, 1e-2],
        nlive=150, walks=25, slices=5, dynesty_sample='rslice', n_procs=2,
        results_output_folder='out', final_lightcurve_folder='curves',
        plot_folder='plots', plot=True)
    r = pd.read_csv('out/Complete_results.csv')
    d = r[r.Parameter.str.match(r'^d\d')]
    model = lambda name: d[d.Parameter.str.endswith(f'_{name}')]
    wfc3, poly = model(2), model(0)
    assert model(1).empty                                     # the detrended curve has none
    assert sorted(set(wfc3.Epoch.astype(int))) == [0, 1] and len(wfc3) == 2 * 5
    assert sorted(set(poly.Epoch.astype(int))) == [2, 3] and len(poly) == 2 * 2   # nth order 2: two each
    for f, rp in depths.items():
        fitted = float(r[(r.Parameter == 'rp/r*') & (r.Filter.astype(str) == str(f))].Best.iloc[0])
        assert abs(fitted - rp) < 0.01, (f, fitted, rp)
    # each visit has its own coefficients: the reverse-scan offsets s are 1.002 and 0.998. (The ramp rate a is not used:
    # with the first exposure of every orbit dropped and b of 5 to 6 the ramp has saturated, so a is nearly unconstrained.)
    q = {int(e): [float(g[g.Parameter == f'd{k}_2'].Best.iloc[0]) for k in range(5)]
         for e, g in wfc3.assign(Epoch=wfc3.Epoch.astype(int)).groupby('Epoch')}
    s0, s1 = coefficients(q[0])[0], coefficients(q[1])[0]
    assert s0 > s1 and abs(s0 - 1.002) < 0.002 and abs(s1 - 0.998) < 0.002, (s0, s1)
