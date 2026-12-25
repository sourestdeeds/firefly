"""
Kepler and K2 light curves and the exposure smearing (ADR 0028).

The FITS fixtures are real MAST files trimmed to one transit (tests/fixtures/README.md). No network is used.
"""
import io
import os
import tarfile
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from firefly import supersample
from firefly.missions import FilterSet, KeplerMission, K2Mission
from firefly.missions import kepler as kep

FIX = Path(__file__).parent / 'fixtures' / 'kepler'
# NASA Exoplanet Archive composite ephemerides (cache of 2026-12-12): independent of the FITS files
KEPLER7B = dict(file='kepler7_q2_llc.fits', t0=2454967.27687, period=4.8854892, depth=0.0073)
K2237B = dict(file='k2237_c111_llc.fits', t0=2457706.61618, period=2.18053332, depth=0.0156)


def dip_centre(frame):
    '''Mean time of the points in the lower half of the dip, in BJD.'''
    flux = frame['Flux'] / frame['Flux'].median()
    low = flux < 1 - 0.5 * (1 - flux.min())
    return frame['Time'][low].mean()


@pytest.mark.parametrize('case', [KEPLER7B, K2237B], ids=['kepler', 'k2'])
def test_time_is_bjd_and_the_transit_is_where_the_archive_says(case):
    with fits.open(FIX / case['file']) as hdul:
        frame = kep.lightcurve_frame(hdul)
    assert list(frame.columns) == ['Time', 'Flux', 'Flux err']
    epoch = round((frame['Time'].mean() - case['t0']) / case['period'])
    predicted = case['t0'] + epoch * case['period']
    assert abs(dip_centre(frame) - predicted) < 15 / 1440        # 15 minutes
    flux = frame['Flux'] / frame['Flux'].median()
    assert 0.8 * case['depth'] < 1 - flux.min() < 1.3 * case['depth']


def test_quality_flagged_and_non_finite_points_are_dropped():
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        raw = hdul[1].data
        flagged = int((raw['SAP_QUALITY'] != 0).sum())
        assert flagged > 0
        frame = kep.lightcurve_frame(hdul)
        assert len(frame) == len(raw) - flagged
        assert np.isfinite(frame.values).all()


def test_the_reference_time_comes_from_the_header_not_an_assumption():
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        a = kep.lightcurve_frame(hdul)
        hdul[1].header['BJDREFI'] += 1
        b = kep.lightcurve_frame(hdul)
        assert np.allclose(b['Time'] - a['Time'], 1.0)
        del hdul[1].header['BJDREFI']
        with pytest.raises(ValueError, match='time system'):
            kep.lightcurve_frame(hdul)


def test_a_missing_flux_column_is_named():
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        with pytest.raises(ValueError, match='NOPE'):
            kep.lightcurve_frame(hdul, flux='NOPE')


def make_members(tmp_path):
    '''A long and a short cadence file for quarter 2 and a long one for quarter 3, from the fixture.'''
    blobs = {}
    for name, quarter in [('kplr1_llc.fits', 2), ('kplr1_slc.fits', 2), ('kplr2_llc.fits', 3)]:
        with fits.open(FIX / KEPLER7B['file']) as hdul:
            hdul[0].header['QUARTER'] = quarter
            buf = io.BytesIO()
            hdul.writeto(buf)
            blobs[name] = buf.getvalue()
    return blobs


def test_one_cadence_per_fit_so_that_a_filter_has_one_exposure(tmp_path):
    members = make_members(tmp_path)
    assert KeplerMission('Kepler-7 b', str(tmp_path)).quarters(members) == \
        {2: (['kplr1_llc.fits'], 'long'), 3: (['kplr2_llc.fits'], 'long')}           # long is the default
    assert KeplerMission('x', str(tmp_path), cadence='short').quarters(members) == {2: (['kplr1_slc.fits'], 'short')}
    with pytest.raises(ValueError):
        KeplerMission('x', str(tmp_path), cadence='auto')


def test_every_short_cadence_file_of_a_quarter_is_kept(tmp_path):
    # Kepler short cadence comes as one file per month, three per quarter, all with the same QUARTER header
    # (MAST's kplr<id>_sc_Q000333333000000000.tar holds 3 files for each of quarters 3 to 8)
    members = make_members(tmp_path)
    members['kplr0_slc.fits'] = members['kplr1_slc.fits']
    members['kplr9_slc.fits'] = members['kplr1_slc.fits']
    got = KeplerMission('x', str(tmp_path), cadence='short').quarters(members)
    assert got == {2: (['kplr0_slc.fits', 'kplr1_slc.fits', 'kplr9_slc.fits'], 'short')}


def test_fetch_joins_the_files_of_a_quarter_in_time_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    blobs, starts = {}, {'kplr1_slc.fits': 20., 'kplr2_slc.fits': 0., 'kplr3_slc.fits': 10.}
    for name, shift in starts.items():                 # three months, delivered out of order, one quarter
        with fits.open(FIX / KEPLER7B['file']) as hdul:
            hdul[0].header['QUARTER'] = 4
            hdul[1].data['TIME'] = hdul[1].data['TIME'] + shift
            buf = io.BytesIO()
            hdul.writeto(buf)
            blobs[name] = buf.getvalue()
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        single = kep.lightcurve_frame(hdul)
    tarbuf = io.BytesIO()
    with tarfile.open(fileobj=tarbuf, mode='w') as tar:
        for name, blob in blobs.items():
            info = tarfile.TarInfo(name)
            info.size = len(blob)
            tar.addfile(info, io.BytesIO(blob))
    mission = KeplerMission('Kepler-7 b', 'run', cadence='short')
    monkeypatch.setattr(mission, 'search', lambda: fake_search(mission, ['http://x/y.tar']))
    monkeypatch.setattr(kep, '_get', lambda url, attempts=5: tarbuf.getvalue())
    out = list(mission.fetch(FilterSet()))
    assert [Path(c).name for _, c in out] == ['kepler_q04_short.csv']
    got = pd.read_csv(out[0][1])
    assert len(got) == 3 * len(single)                  # nothing dropped: each file overwrote the last before
    assert got['Time'].is_monotonic_increasing


def fake_search(mission, urls):
    return pd.DataFrame({'target_name': ['kplr005780885'] * len(urls), 'dataURL': urls,
                         'provenance_name': ['Kepler'] * len(urls), 'obs_id': ['a'] * len(urls)})


def test_fetch_yields_one_csv_per_quarter_with_the_filter_registered(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    members = make_members(tmp_path)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w') as tar:
        for name, blob in members.items():
            info = tarfile.TarInfo(f'../escape/{name}')      # a hostile path must not matter
            info.size = len(blob)
            tar.addfile(info, io.BytesIO(blob))
    mission = KeplerMission('Kepler-7 b', 'run')
    monkeypatch.setattr(mission, 'search', lambda: fake_search(mission, ['http://x/y.tar']))
    monkeypatch.setattr(kep, '_get', lambda url, attempts=5: buf.getvalue())
    filters = FilterSet()
    out = list(mission.fetch(filters))
    assert [Path(c).name for _, c in out] == ['kepler_q02_long.csv', 'kepler_q03_long.csv']
    assert all(Path(c).is_file() and str(tmp_path) in c for _, c in out)
    assert not (tmp_path.parent / 'escape').exists()
    assert filters.labels == ['Kepler'] and filters.rows[0][1].endswith('Filters/Kepler_filter.csv')
    assert os.path.isfile(filters.rows[0][1])


def test_k2_fetch_and_the_empty_case(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    mission = K2Mission('K2-237 b', 'run')
    blob = (FIX / K2237B['file']).read_bytes()
    found = pd.DataFrame({'target_name': ['ktwo229426032'], 'dataURL': ['mast:K2/x_llc.fits'],
                          'provenance_name': ['K2'], 'obs_id': ['ktwo229426032-c111_lc']})
    monkeypatch.setattr(mission, 'search', lambda: found)
    monkeypatch.setattr(kep, '_get', lambda url, attempts=5: blob)
    filters = FilterSet()
    out = list(mission.fetch(filters))
    assert [Path(c).name for _, c in out] == ['k2_c111.csv']
    assert 'K2 is experimental' in capsys.readouterr().out              # Aigrain et al.: the PDC correction alone is not sufficient for K2
    assert filters.rows[0][1].endswith('Filters/Kepler_filter.csv')      # K2 uses the Kepler detector
    monkeypatch.setattr(mission, 'search', lambda: found.iloc[0:0])
    assert list(mission.fetch(FilterSet())) == []
    assert 'no K2 light curves' in capsys.readouterr().out


def test_the_filter_files_cover_the_published_bands():
    kepler = pd.read_csv(Path(kep.DATA_DIR) / 'Filters' / 'Kepler_filter.csv', comment='#', header=None)
    wl, tr = kepler[0].values, kepler[1].values
    band = wl[tr > 0.05 * tr.max()]
    # Koch et al. (arXiv:1001.0268): more than 5% response only from 423 to 897 nm. The table is on a 5 nm grid.
    assert 415 <= band.min() <= 430 and 885 <= band.max() <= 900


# --- exposure smearing ---------------------------------------------------------------------------------------

EXPOSURE = 0.018811         # d: INT_TIME 6.0198 s times NUM_FRM 270, the header of the fixtures
EPOCHS = 8


def test_the_exposure_is_read_from_the_header():
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        assert kep.exposure_days(hdul) == pytest.approx(EXPOSURE, rel=1e-4)
        del hdul[1].header['NUM_FRM']
        with pytest.raises(ValueError, match='exposure'):
            kep.exposure_days(hdul)


def test_a_mission_records_its_exposure_and_refuses_two_of_them(tmp_path):
    mission = K2Mission('K2-237 b', str(tmp_path))
    with fits.open(FIX / K2237B['file']) as hdul:
        mission.note_exposure(hdul)
        assert mission.exposure == pytest.approx(EXPOSURE, rel=1e-4)
        hdul[1].header['NUM_FRM'] = 9                                  # a short cadence file
        with pytest.raises(ValueError, match='cannot share one filter'):
            mission.note_exposure(hdul)
        short = KeplerMission('x', str(tmp_path), cadence='short')
        short.note_exposure(hdul)
        assert short.exposure is None                                 # 54 s: nothing to smear


def test_factors():
    assert supersample.factor_for(None) == 1
    assert supersample.factor_for(120 / 86400) == 1             # a 2 minute exposure is left as it is
    assert supersample.factor_for(EXPOSURE) == supersample.FALLBACK       # the fallback when the transit is not known


class Curve:
    def __init__(self, times, filter_idx):
        self.times, self.filter_idx = times, filter_idx


def transit():
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0., 2.2, 0.1, 7., 86., 0., 90.
    p.limb_dark, p.u = 'quadratic', [0.4, 0.2]
    return p


def test_only_the_filters_that_are_given_an_exposure_are_smeared_and_all_is_restored():
    import firefly.transitfit._likelihood as lk
    import firefly.transitfit.retriever as retriever
    original_init, original_run = lk.LikelihoodCalculator.__init__, retriever._run_batch
    p = transition = transit()
    t_long = np.arange(-0.15, 0.15, 1765.5 / 86400)
    t_other = np.arange(-0.15, 0.15, 1765.5 / 86400)               # same cadence, but another filter
    plain = batman.TransitModel(p, t_long).light_curve(p)
    with supersample.supersampled({0: (EXPOSURE, 14)}) as patched:
        assert patched >= 1
        supersample._curves[:] = [Curve(t_long, 0), Curve(t_other, 1)]
        smeared_model = lk.batman.TransitModel(p, t_long)
        other_model = lk.batman.TransitModel(p, t_other)
        unknown = lk.batman.TransitModel(p, np.copy(t_long))       # not one of the curves: left alone
        assert smeared_model.supersample_factor == 14 and smeared_model.exp_time == pytest.approx(EXPOSURE * 13 / 14)
        assert other_model.supersample_factor == 1 and unknown.supersample_factor == 1
        assert retriever._run_batch is supersample.run_batch
    assert lk.batman is batman and retriever._run_batch is original_run
    assert lk.LikelihoodCalculator.__init__ is original_init and 'FIREFLY_EXPOSURES' not in os.environ
    smeared = smeared_model.light_curve(p)
    assert np.abs(plain - smeared).max() > 5e-4                    # larger than Kepler's noise on a bright star
    middles = (np.arange(14) + 0.5) / 14 * EXPOSURE - EXPOSURE / 2                       # 14 equal slices of the exposure, without batman's sub-exposures
    direct = batman.TransitModel(p, (t_long[:, None] + middles).ravel()).light_curve(p).reshape(len(t_long), -1).mean(axis=1)
    assert np.allclose(smeared, direct, atol=2e-6, rtol=0)


def test_the_patch_is_undone_when_the_block_raises():
    import firefly.transitfit._likelihood as lk
    with pytest.raises(RuntimeError):
        with supersample.supersampled({0: (EXPOSURE, 14)}):
            raise RuntimeError
    assert lk.batman is batman and 'FIREFLY_EXPOSURES' not in os.environ


def test_a_spawned_worker_gets_the_wrapper_and_the_exposures():
    # TransitFit runs its batches in a multiprocessing pool, and macOS spawns workers that import
    # TransitFit afresh, so a patch made in this process cannot reach them: the wrapper must be importable
    # by name and the exposures must travel in the environment.
    import pickle
    import subprocess
    import sys
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))       # the Firefly under test, not one that is installed
    code = (f'import sys; sys.path.insert(0, {root!r}); '
            'import pickle, os; f = pickle.loads(bytes.fromhex(sys.argv[1])); '
            'import firefly.transitfit.retriever as r; import firefly.supersample as s; '
            'print(f.__module__, f.__name__, r._run_batch is s.ORIGINAL_RUN_BATCH, s.exposures())')
    with supersample.supersampled({0: (EXPOSURE, 14)}):
        env = dict(os.environ)
        blob = pickle.dumps(supersample.run_batch).hex()
    out = subprocess.run([sys.executable, '-I', '-c', code, blob], capture_output=True, text=True, env=env,
                         check=True).stdout.split()
    assert out[:3] == ['firefly.supersample', 'run_batch', 'True'] and 'EXPOSURE' not in out
    assert out[3].startswith('{0:')


def synthetic(root, smear, seed=3):
    """Three epochs of a transit sampled every 29.4 minutes, with the exposure smeared into each point."""
    rng = np.random.default_rng(seed)
    rows = []
    for epoch in range(EPOCHS):
        t0 = 100. + epoch * 2.2
        time = np.arange(t0 - 0.3, t0 + 0.3, 1765.5 / 86400)
        m = batman.TransitParams()
        m.t0, m.per, m.rp, m.a, m.inc, m.ecc, m.w = t0, 2.2, 0.1, 7., 88., 0., 90.
        m.limb_dark, m.u = 'quadratic', [0.4, 0.2]
        flux = batman.TransitModel(m, time, supersample_factor=14 if smear else 1,
                                   exp_time=EXPOSURE if smear else 0.).light_curve(m)
        flux = flux + rng.normal(0, 1e-4, time.size)
        path = root / f'curve{epoch}.csv'
        pd.DataFrame({'Time': time, 'Flux': flux, 'Flux_err': 1e-4}).to_csv(path, index=False)
        rows.append([str(path), 0, 0, epoch, 0])
    pd.DataFrame(rows, columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']).to_csv(root / 'data.csv', index=False)
    pd.DataFrame([['P', 'fixed', 2.2, '', ''], ['t0', 'gaussian', 100., 7e-3, ''],
                  ['a', 'gaussian', 7. / 215.032, 7. / 215.032 * 0.2, ''], ['inc', 'gaussian', 86., 4., ''],
                  ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''], ['rp', 'uniform', 0.05, 0.15, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(root / 'priors.csv', index=False)
    pd.DataFrame([[0, 423, 897]], columns=['filter_idx', 'low_wl', 'high_wl']).to_csv(root / 'filters.csv', index=False)


def test_a_real_transitfit_folded_fit_smears_every_model_including_the_folded_curve(tmp_path, monkeypatch):
    # Real TransitFit 4.3.0, folded mode, one filter: the case the advisor flagged for ADR 0028. Each epoch is
    # fitted alone and then the epochs are folded into one curve whose time step is no longer the cadence, so
    # the exposure has to come from the filter. A spy records every model TransitFit builds.
    # Whether the fitted values are right is NOT tested here: with 8 short epochs, free limb darkening and
    # nlive 400 the fit does not pin them down (a first attempt gave a/R* 7.9 to 9.4 for a true 7.0 with and
    # without the smearing); that is for real planets, with the scoreboard.
    from firefly.transitfit import run_retrieval
    monkeypatch.chdir(tmp_path)
    seen = []

    class Spy:
        def __getattr__(self, name):
            return getattr(batman, name)

        @staticmethod
        def TransitModel(params, t, *args, **kwargs):
            seen.append((len(t), kwargs.get('supersample_factor', 1), kwargs.get('exp_time')))
            return batman.TransitModel(params, t, *args, **kwargs)

    synthetic(tmp_path, smear=True)
    np.random.seed(1)
    with supersample.supersampled({0: (EXPOSURE, 14)}):
        monkeypatch.setattr(supersample, 'batman', Spy())       # after the patch, which compares with the real module
        run_retrieval(str(tmp_path / 'data.csv'), str(tmp_path / 'priors.csv'), str(tmp_path / 'filters.csv'),
                      host_r=(1.0, 0.01), fitting_mode='folded', ld_fit_method='independent', normalise=True,
                      detrend=True, detrending_list=[['nth order', 1]], detrending_limits=[[-1, 1]],
                      nlive=50, walks=10, slices=3, dynesty_sample='rslice', plot=False,
                      results_output_folder='out', final_lightcurve_folder='curves', plot_folder='plots')
    # 1000 points is the dense grid TransitFit draws for its plots; it is not a curve and is left as it is
    curves = [(n, f, e) for n, f, e in seen if n != 1000]
    lengths = sorted({n for n, _, _ in curves})
    assert lengths == [30, 8 * 30]                                    # each epoch alone, and the folded curve
    assert {f for _, f, _ in curves} == {14}                          # every one of them smeared
    assert all(e == pytest.approx(EXPOSURE * 13 / 14) for _, _, e in curves)        # the middles of 14 slices of the exposure
    assert {f for n, f, _ in seen if n == 1000} == {1}
    monkeypatch.undo()
    import firefly.transitfit._likelihood as lk
    assert lk.batman is batman                                       # the real module is put back, though the name in supersample was another one at the end


def test_kepler_cadence_reaches_the_mission_and_a_bad_value_stops_the_run_early(tmp_path):
    from firefly.config import FitConfig
    config = FitConfig(mission='kepler', kepler_cadence='short')
    config.resolve()
    assert KeplerMission.from_config('Kepler-7 b', str(tmp_path), config).cadence == 'short'
    assert FitConfig(mission='kepler').kepler_cadence == 'long'
    with pytest.raises(ValueError, match="kepler_cadence must be 'long' or 'short'"):
        FitConfig(mission='kepler', kepler_cadence='auto').resolve()


def test_kepler_fits_take_the_normalised_flux_defaults():
    # Kepler and K2 go through Retrieval: flux is divided by its median per curve, so the +-1 detrending
    # limits of the multi-mission path are right (the +-1000 of TESS in e-/s would let the polynomial run away),
    # and a noise term per curve is on, since the pipeline errors are photon noise only.
    from firefly.config import FitConfig
    for mission in ('kepler', 'k2', ['kepler', 'k2']):
        config = FitConfig(mission=mission)
        config.resolve()
        assert not config.tess_only
        assert config.detrending_limits == [[-1, 1]] and config.error_scaling is True
        assert config.ldtk_uncertainty_multiplier == 1.


@pytest.mark.parametrize('name', ['TESS', 'Kepler', 'CHEOPS'])
def test_every_filter_file_reads_as_two_columns_the_way_transitfit_reads_it(name):
    # TransitFit: pd.read_csv(path, sep=delimiter, dtype=float).values.T with delimiter None. A long comment as the
    # header made the delimiter sniffer find three columns, which pandas with comment='#' does not show.
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        profile = pd.read_csv(Path(kep.DATA_DIR) / 'Filters' / f'{name}_filter.csv', sep=None, dtype=float).values.T
    assert profile.shape[0] == 2 and np.isfinite(profile).all()
    assert np.all(np.diff(profile[0]) > 0) and 0 < profile[1].max() <= 1.01


# --- the number of sub-exposures follows the transit (Kipping, arXiv:1004.3741) ---------------------------------

KEPLER7B_TRANSIT = dict(period=4.8855, k=0.0807, a_over_rstar=6.64, inc=85.2)      # the dry-run priors of Kepler-7 b
TRES2B_TRANSIT = dict(period=2.4706, k=0.125, a_over_rstar=7.94, inc=83.97)         # NASA consensus, a deep short-ingress transit


def model_error(n, transit, exposure, cadence, shift):
    """The independent check: the worst difference of the model a run makes from an integral over 1,000 slices made without batman's sub-exposures, at one phasing."""
    import numpy as np
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = 0., transit['period'], transit['k'], transit['a_over_rstar'], \
        transit['inc'], 0., 90., 'quadratic', [0.45, 0.2]
    t = np.arange(-0.3, 0.3, cadence) + shift
    slices = (np.arange(1000) + 0.5) / 1000 * exposure - exposure / 2
    ref = batman.TransitModel(p, (t[:, None] + slices).ravel(), max_err=0.1).light_curve(p).reshape(len(t), -1).mean(axis=1)
    model = batman.TransitModel(p, t, supersample_factor=n, exp_time=supersample.spread(exposure, n), max_err=0.1).light_curve(p) if n > 1 \
        else batman.TransitModel(p, t).light_curve(p)
    return np.abs(model - ref).max()


def test_the_factor_meets_the_criterion_and_the_rung_below_does_not_always():
    n = supersample.required_factor(EXPOSURE, 0.0204336, sigma=40e-6, **KEPLER7B_TRANSIT)
    assert n == 5                                                    # 12 ppm at 5 sub-exposures and 35 at 3, against half of 40 ppm
    worst = max(model_error(n, KEPLER7B_TRANSIT, EXPOSURE, 0.0204336, s) for s in (0, 0.004, 0.009, 0.014))
    assert worst <= 0.5 * 40e-6 * 1.5        # the function tried 13 phasings, this checks four of them, with some slack
    below = supersample.LADDER[supersample.LADDER.index(n) - 1]
    assert max(model_error(below, KEPLER7B_TRANSIT, EXPOSURE, 0.0204336, s)
               for s in [i * 0.0204336 / 13 for i in range(13)]) > 0.5 * 40e-6


def test_a_deeper_sharper_transit_needs_more_sub_exposures_and_a_noisier_curve_fewer():
    kepler7 = supersample.required_factor(EXPOSURE, 0.0204336, sigma=87e-6, **KEPLER7B_TRANSIT)
    tres2 = supersample.required_factor(EXPOSURE, 0.0204336, sigma=80e-6, **TRES2B_TRANSIT)
    noisy = supersample.required_factor(EXPOSURE, 0.0204336, sigma=300e-6, **TRES2B_TRANSIT)
    assert tres2 > kepler7 and noisy < tres2
    assert tres2 == 5 and kepler7 == 3                                # 41 and 15 before the sub-exposures were the middles of their slices (ADR 0028, amended)


@pytest.mark.parametrize('transit', [KEPLER7B_TRANSIT, TRES2B_TRANSIT])
def test_the_sub_exposures_are_the_middles_of_equal_slices(transit, monkeypatch):
    """Criteria 1 and 2 of the amendment: nearer to the integral at every rung than batman's own spacing, and never more of them asked for."""
    now = {n: model_error(n, transit, EXPOSURE, 0.0011, 0.) for n in supersample.LADDER[1:]}
    asked = [supersample.required_factor(EXPOSURE, 0.0204336, sigma=s, **transit) for s in (40e-6, 80e-6, 300e-6)]
    monkeypatch.setattr(supersample, 'spread', lambda exposure, n: exposure)
    before = {n: model_error(n, transit, EXPOSURE, 0.0011, 0.) for n in supersample.LADDER[1:]}
    assert all(now[n] < before[n] for n in now) and now[11] < before[11] / 5
    assert all(a <= supersample.required_factor(EXPOSURE, 0.0204336, sigma=s, **transit) for a, s in zip(asked, (40e-6, 80e-6, 300e-6)))


def test_a_short_exposure_needs_no_smearing():
    assert supersample.required_factor(120 / 86400, 120 / 86400, sigma=200e-6, **KEPLER7B_TRANSIT) == 1


def test_the_settings_travel_with_the_factor(monkeypatch):
    with supersample.supersampled({0: (EXPOSURE, 21), 1: EXPOSURE}):
        assert supersample.settings()[0] == (EXPOSURE, 21)
        assert supersample.settings()[1] == (EXPOSURE, supersample.FALLBACK)     # an exposure alone gets the fallback
    assert supersample.settings() == {}


def retrieval_with_priors(tmp_path, a_au=0.06067, k_low=0.0424, k_high=0.1272, inc=85.161):
    from types import SimpleNamespace
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    rows = [['P', 'gaussian', 4.8854892, 0.0049, None], ['t0', 'gaussian', 2454967.2769, 0.007, None],
            ['a', 'gaussian', a_au, a_au * 0.2, None], ['inc', 'gaussian', inc, 17.0, None], ['rp', 'uniform', k_low, k_high, 0]]
    pd.DataFrame(rows, columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(tmp_path / 'priors.csv', index=False)
    retrieval = Retrieval('Kepler-7 b', FitConfig(mission='kepler'))
    retrieval.priors_csv = str(tmp_path / 'priors.csv')
    retrieval.host_r = (1.966, 0.1)
    with fits.open(FIX / KEPLER7B['file']) as hdul:
        kep.lightcurve_frame(hdul).to_csv(tmp_path / 'curve.csv', index=False)
    return retrieval, SimpleNamespace(curves=[(str(tmp_path / 'curve.csv'), 0)])


def test_the_run_chooses_the_factor_from_its_priors_and_its_curves(tmp_path):
    retrieval, curves = retrieval_with_priors(tmp_path)
    mission = KeplerMission('Kepler-7 b', str(tmp_path))
    mission.exposure = EXPOSURE
    (exposure, n), = retrieval.smearing_factors([mission], curves).values()
    assert exposure == EXPOSURE and 3 <= n <= 7
    # the same planet with a sixth of the noise needs more sub-exposures, and a mission with no exposure none
    quiet = tmp_path / 'quiet'
    quiet.mkdir()
    retrieval2, curves2 = retrieval_with_priors(quiet)
    frame = pd.read_csv(quiet / 'curve.csv')
    frame['Flux err'] /= 6
    frame.to_csv(quiet / 'curve.csv', index=False)
    assert retrieval2.smearing_factors([mission], curves2)[0][1] > n
    assert retrieval.smearing_factors([KeplerMission('x', str(tmp_path))], curves) == {}


def test_a_transit_that_cannot_be_set_up_falls_back_and_says_so(tmp_path, capsys):
    retrieval, curves = retrieval_with_priors(tmp_path)
    retrieval.host_r = (0., 0.)                                      # a/R* would be infinite
    mission = KeplerMission('Kepler-7 b', str(tmp_path))
    mission.exposure = EXPOSURE
    assert retrieval.smearing_factors([mission], curves)[0] == (EXPOSURE, supersample.FALLBACK)
    assert 'Unable to choose the number of steps for the long exposures' in capsys.readouterr().out
