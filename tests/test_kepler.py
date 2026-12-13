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


def test_short_cadence_replaces_long_in_the_same_quarter(tmp_path):
    members = make_members(tmp_path)
    picked = KeplerMission('Kepler-7 b', str(tmp_path)).quarters(members)
    assert picked == {2: ('kplr1_slc.fits', 'short'), 3: ('kplr2_llc.fits', 'long')}
    assert KeplerMission('x', str(tmp_path), cadence='long').quarters(members) == \
        {2: ('kplr1_llc.fits', 'long'), 3: ('kplr2_llc.fits', 'long')}
    with pytest.raises(ValueError):
        KeplerMission('x', str(tmp_path), cadence='fast')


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
    assert [Path(c).name for _, c in out] == ['kepler_q02_short.csv', 'kepler_q03_long.csv']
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

def test_factors():
    assert supersample.factor_for(120 / 86400) == 1             # TESS: untouched
    assert supersample.factor_for(58.9 / 86400) == 1            # Kepler short cadence
    assert supersample.factor_for(1765.5 / 86400) == 15         # long cadence: 2 minute sub-steps
    assert supersample.exposure_of([0., 0.02, 0.04]) == pytest.approx(0.02)
    assert supersample.exposure_of([1.]) == 0.


def transit():
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0., 2.2, 0.1, 7., 86., 0., 90.
    p.limb_dark, p.u = 'quadratic', [0.4, 0.2]
    return p


def test_long_cadence_models_are_smeared_only_inside_the_block_and_restored():
    import transitfit._likelihood as lk
    p = transit()
    t = np.arange(-0.15, 0.15, 1765.5 / 86400)
    plain = batman.TransitModel(p, t).light_curve(p)
    with supersample.supersampled() as patched:
        assert patched >= 1
        model = lk.batman.TransitModel(p, t)
        smeared = model.light_curve(p)
        short = lk.batman.TransitModel(p, np.arange(-0.15, 0.15, 120 / 86400))
        assert model.supersample_factor == 15 and short.supersample_factor == 1
    assert lk.batman is batman
    assert np.abs(plain - smeared).max() > 5e-4                 # larger than Kepler's noise on a bright star
    # the same answer as batman's own supersampling, so the patch adds nothing of its own
    direct = batman.TransitModel(p, t, supersample_factor=15, exp_time=1765.5 / 86400).light_curve(p)
    assert np.allclose(smeared, direct)


def test_the_block_restores_transitfit_when_it_raises():
    import transitfit._likelihood as lk
    with pytest.raises(RuntimeError):
        with supersample.supersampled():
            raise RuntimeError
    assert lk.batman is batman
