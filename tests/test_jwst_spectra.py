"""White-light curves summed from the JWST spectra (ADR 0061). The fixture is cut from a real file (tests/fixtures/README.md); a small server stands in for MAST, so the reading by parts is the real one."""
import http.server
import pathlib
import threading

import batman
import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.table import Table

from firefly.analysis.ephemeris import transit_shape
from firefly.analysis.preflight import contacts, curve_depth
from firefly.missions import FilterSet, jwst, jwst_spectra as js

FILE = pathlib.Path(__file__).parent / 'fixtures' / 'jwst_x1dints' / 'hatp12b_g395m_x1dints.fits'
BAND = (2900, 5200)
RP, A, INC, P, T0 = 0.1406, 11.78, 89., 3.21305773, 59986.92548        # HAT-P-12 b: NASA's shape, and the transit ExoClock's ephemeris predicts (BJD_TDB - 2400000.5)


@pytest.fixture
def server():
    """serve(bytes) gives a url; `server.asked` lists the ranges asked for; `server.whole` makes it ignore them."""
    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            data, asked = self.server.data, self.headers.get('Range')
            self.server.files.add(self.path.split('/')[-1])
            if asked and not self.server.whole:
                a, b = (int(v) for v in asked.split('=')[1].split('-'))
                part = data[a:b + 1]
                self.server.asked.append((a, a + len(part)))
                self.send_response(206)
                self.send_header('Content-Range', f'bytes {a}-{a + len(part) - 1}/{len(data)}')
            else:
                part = data
                self.send_response(200)
            if self.server.short and len(self.server.asked) > 1:
                part = part[:-1]
            self.send_header('Content-Length', str(len(part)))
            self.end_headers()
            self.wfile.write(part)

        def log_message(self, *a):
            pass
    class Server(http.server.ThreadingHTTPServer):
        request_queue_size = 64
    s = Server(('127.0.0.1', 0), Handler)
    s.files = set()
    s.asked, s.whole, s.short, s.data = [], False, False, FILE.read_bytes()
    s.url = f'http://127.0.0.1:{s.server_port}/'
    threading.Thread(target=s.serve_forever, daemon=True).start()
    yield s
    s.shutdown()


def changed(change, tmp_path):
    """The bytes of the fixture after change(list of HDUs)."""
    with fits.open(FILE) as h:
        new = change([x.copy() for x in h])
        fits.HDUList(new).writeto(tmp_path / 'x.fits', overwrite=True)
    return (tmp_path / 'x.fits').read_bytes()


def real():
    return fixture_spectra()['NRS1']


def fixture_spectra(order=1, detectors=None, data=None):
    """read_spectra on local bytes, without a server."""
    class Local(js.RemoteFile):
        def get(self, start, stop):
            self.size = len(data)
            return data[start:min(stop, self.size)]
    data = data or FILE.read_bytes()
    return js.read_spectra(Local('here'), order, detectors)


def test_the_file_is_read_as_astropy_reads_it(server):
    got = js.read_spectra(js.RemoteFile(server.url))
    assert list(got) == ['NRS1']
    with fits.open(FILE) as h:
        tables = [x.data for x in h if x.name == 'EXTRACT1D']
        assert len(tables) == 3
        for name, column in (('time', 'TDB-MID'), ('flux', 'FLUX'), ('error', 'FLUX_ERROR')):
            np.testing.assert_array_equal(getattr(got['NRS1'], name), np.concatenate([t[column] for t in tables]))
        np.testing.assert_array_equal(got['NRS1'].wavelength, tables[0]['WAVELENGTH'][0])
    assert got['NRS1'].flux.shape == (69, 60)


def test_only_the_columns_are_asked_for_when_the_rows_are_wide(server, tmp_path):
    def widen(hdus):
        for i, x in enumerate(hdus[1:], 1):
            wide = fits.Column('SURF_BRIGHT', '20000D', array=np.zeros((len(x.data), 20000)))
            hdus[i] = fits.BinTableHDU.from_columns(list(x.columns) + [wide] + [fits.Column('TDB-END', 'D', array=x.data['TDB-MID'])], name='EXTRACT1D')
            hdus[i].header['DETECTOR'] = 'NRS1'
        return hdus
    server.data = changed(widen, tmp_path)
    remote = js.RemoteFile(server.url)
    np.testing.assert_array_equal(js.read_spectra(remote)['NRS1'].flux, real().flux)
    assert remote.fetched == sum(b - a for a, b in server.asked) < 0.1 * remote.size


def test_neighbours_are_asked_for_together_and_no_request_is_too_large(server, monkeypatch):
    remote = js.RemoteFile(server.url)
    server.asked.clear()
    spans = [(0, 10), (20, 30), (100000, 100010), (100500, 100600)]
    assert remote.pieces(spans) == [server.data[a:b] for a, b in spans]
    assert sorted(server.asked) == [(0, 30), (100000, 100600)]
    monkeypatch.setattr(js, 'CHUNK', 200)
    server.asked.clear()
    assert remote.pieces(spans) == [server.data[a:b] for a, b in spans] and len(server.asked) == 3


def test_a_server_that_ignores_the_range_or_cuts_the_answer_short_is_refused(server):
    server.whole = True
    with pytest.raises(OSError, match='does not send parts'):
        js.RemoteFile(server.url)
    server.whole, server.short = False, True
    with pytest.raises(OSError, match='asked for'):
        js.read_spectra(js.RemoteFile(server.url))


def test_segments_are_put_in_the_order_of_time(tmp_path):
    out = fixture_spectra(data=changed(lambda h: [h[0], h[3], h[1], h[2]], tmp_path))['NRS1']
    assert (np.diff(out.time) > 0).all()
    np.testing.assert_array_equal(out.flux, real().flux)
    np.testing.assert_array_equal(out.error, real().error)


def test_orders_and_detectors_are_kept_apart(tmp_path):
    def orders(h):
        for x, order in zip(h[1:], (1, 2, 1)):
            x.header['SPORDER'] = order
        return h
    data = changed(orders, tmp_path)
    assert len(fixture_spectra(1, data=data)['NRS1'].time) == 46 and len(fixture_spectra(2, data=data)['NRS1'].time) == 23

    def detectors(h):
        h[2].header['DETECTOR'] = 'NRS2'
        return h
    data = changed(detectors, tmp_path)
    assert {d: len(s.time) for d, s in fixture_spectra(data=data).items()} == {'NRS1': 46, 'NRS2': 23}
    assert list(fixture_spectra(detectors=['NRS2'], data=data)) == ['NRS2']
    with pytest.raises(ValueError, match='no such spectra'):
        fixture_spectra(detectors=['NRS3'], data=data)


def test_a_layout_or_a_grid_that_is_not_known_is_refused(tmp_path):
    def rename(h):
        h[1].columns['TDB-MID'].name = 'MJD-AVG'
        return h
    with pytest.raises(ValueError, match='layout that is not known'):
        fixture_spectra(data=changed(rename, tmp_path))

    def shift(h):
        h[2].data['WAVELENGTH'] += 0.001
        return h
    with pytest.raises(ValueError, match='wavelengths of NRS1 change'):
        fixture_spectra(data=changed(shift, tmp_path))


def test_the_channels_without_signal_are_left_out_of_a_real_file():
    """MAST's sum over all channels of this observation scatters by more than its flux; the good channels give the transit of HAT-P-12 b."""
    spectra = real()
    keep, inside = js.good_channels(spectra, BAND)
    assert keep.sum() == 35 and (inside & ~keep).sum() == 6
    assert spectra.wavelength[inside & ~keep].min() > 5.1            # the red end
    made = js.white_light(spectra, BAND)
    assert (made.channels, made.left_out) == (35, 6)
    assert js.noise(np.nansum(spectra.flux, axis=1)) > 0.3 * abs(np.median(np.nansum(spectra.flux, axis=1)))
    assert js.noise(made.flux) < 2e-3
    shape = transit_shape(P, RP, A, INC)
    depth, error = curve_depth(made.time, made.flux, made.error, T0, contacts(shape), shape)
    assert depth / error > 20 and 0.8 < depth < 1.1


def test_only_the_channels_of_the_band_are_summed():
    spectra = real()
    keep, inside = js.good_channels(spectra, (3500, 4000))
    assert keep.any() and (spectra.wavelength[inside] >= 3.5).all() and (spectra.wavelength[inside] <= 4.0).all() and (keep <= inside).all()
    made = js.white_light(spectra, (3500, 4000))
    np.testing.assert_allclose(made.flux, spectra.flux[:, keep].sum(axis=1) / np.median(spectra.flux[:, keep], axis=0).sum(), rtol=1e-9)
    np.testing.assert_allclose(made.error, np.sqrt((spectra.error[:, keep] ** 2).sum(axis=1)) / np.median(spectra.flux[:, keep], axis=0).sum(), rtol=1e-9)
    with pytest.raises(ValueError, match='no.* usable signal'):
        js.white_light(spectra, (100, 200))


def synthetic(n=300, channels=80, noise=1e-3, seed=1):
    """Spectra with known noise: (Spectra, the median spectrum)."""
    rng = np.random.default_rng(seed)
    light = np.linspace(5., 1., channels)
    flux = light * (1 + noise * rng.normal(size=(n, channels)))
    return js.Spectra(np.linspace(0, 0.25, n), np.linspace(3., 5., channels), flux, np.broadcast_to(noise * light, flux.shape).copy()), light


@pytest.mark.parametrize('spoil', ['noisy', 'negative', 'missing', 'zero'])
def test_a_bad_channel_is_left_out_and_a_good_one_is_not(spoil):
    spectra, _ = synthetic()
    x = spectra.flux[:, 10]
    if spoil == 'noisy':
        x += 0.006 * x * np.random.default_rng(2).normal(size=len(x))
        spectra.flux[:, 11] += 0.003 * spectra.flux[:, 11] * np.random.default_rng(3).normal(size=len(x))      # 3 times the others: kept
    elif spoil == 'negative':
        x *= -1
    elif spoil == 'missing':
        x[:int(0.11 * len(x))] = np.nan
        spectra.flux[:int(0.09 * len(x)), 11] = np.nan       # under a tenth: kept
    else:
        x[:] = 0
    keep, inside = js.good_channels(spectra, BAND)
    assert np.flatnonzero(inside & ~keep).tolist() == [10]


def test_the_rule_does_not_see_the_transit():
    """Criterion 6: a 2% transit multiplied into the spectra leaves the channels and samples as they are and comes back."""
    for spectra in (synthetic()[0], real()):
        shape = transit_shape(3., 0.14, 12., 89.)
        middle = np.median(spectra.time)
        shape.t0 = middle
        dip = batman.TransitModel(shape, spectra.time).light_curve(shape)
        with_transit = spectra._replace(flux=spectra.flux * dip[:, None])
        a, b = js.white_light(spectra, BAND), js.white_light(with_transit, BAND)
        np.testing.assert_array_equal(js.good_channels(spectra, BAND)[0], js.good_channels(with_transit, BAND)[0])
        ratio = b.flux / a.flux
        assert dip.min() < 0.985
        assert abs((1 - ratio.min() / ratio.max()) / (1 - dip.min()) - 1) < 0.01


def test_a_missing_or_outlying_sample_makes_no_dip():
    spectra, light = synthetic()
    clean = js.white_light(spectra, BAND)
    np.testing.assert_allclose(clean.flux, spectra.flux.sum(axis=1) / np.median(spectra.flux, axis=0).sum(), rtol=1e-12)
    spectra.flux[50, 0] = np.nan            # the brightest channel: 2% of the light
    spectra.flux[51, 0] *= 3                # a cosmic ray
    spectra.flux[52, 0] *= 1.005            # 5 sigma: kept
    made = js.white_light(spectra, BAND)
    assert np.abs(made.flux[50:52] - 1).max() < 6e-4 and np.allclose(np.delete(made.flux, [50, 51, 52]), np.delete(clean.flux, [50, 51, 52]), rtol=0, atol=1e-6) and made.flux[52] > clean.flux[52]
    spectra.flux[53] = np.nan
    spectra.flux[54, :35] = np.nan          # 60% of the light gone
    made = js.white_light(spectra, BAND)
    assert np.flatnonzero(~np.isfinite(made.flux)).tolist() == [53, 54]


def test_the_error_is_the_stated_one_only_where_it_is_that_of_the_curve():
    spectra, _ = synthetic(n=2000)
    made = js.white_light(spectra, BAND)
    error, stated = js.flux_error(made.flux, made.error)
    assert stated and np.array_equal(error, made.error) and np.std(made.flux) == pytest.approx(np.median(error), rel=0.05)
    for wrong in (made.error * 1.3, made.error / 2.3, np.r_[np.nan, made.error[1:]], made.error * 0):
        error, stated = js.flux_error(made.flux, wrong)
        assert not stated and len(set(error)) == 1 and error[0] == pytest.approx(np.std(made.flux), rel=0.05)


# --- in the mission ---------------------------------------------------------------------------------------------------
def on_mast(monkeypatch, server, whtlt, spectra=True):
    """MAST with one observation 'o': its white-light table and, unless told not to, the fixture as its spectra."""
    names = ['o_whtlt.ecsv'] * (whtlt is not None) + ['o-other_x1dints.fits', 'o_x1dints.fits'] * spectra + ['o_x1dints.png']
    monkeypatch.setattr(jwst.obs, 'query_criteria', lambda **k: 'observations')
    monkeypatch.setattr(jwst.obs, 'get_product_list', lambda o: Table({'productFilename': names, 'dataURI': ['mast:' + n for n in names]}))
    monkeypatch.setattr(jwst.obs, 'download_products', lambda p, download_dir: Table({'Local Path': ['whtlt']}))
    monkeypatch.setattr(jwst.Table, 'read', lambda path: whtlt)
    monkeypatch.setattr(js, 'MAST_FILE', server.url)


def table(**flux):
    n = 60
    t = np.linspace(59986.8, 59986.95, n)
    good = 100 + np.random.default_rng(0).normal(0, 0.01, n)
    return Table({k: v for d, ok in flux.items() for k, v in ((f'BJD_TDB_{d}', t), (f'whitelight_flux_{d}', good if ok else -good))})


def fetch(tmp_path, monkeypatch, filters):
    monkeypatch.setattr(jwst.JwstMission, 'observations', lambda self: pd.DataFrame([dict(obs_id='o', instrument_name='NIRSPEC/SLIT', filters=filters)]))
    kept = FilterSet()
    return kept, list(jwst.JwstMission('X b', str(tmp_path)).fetch(kept))


def test_an_unusable_g395m_curve_is_made_from_the_spectra(tmp_path, monkeypatch, capsys, server):
    on_mast(monkeypatch, server, table(NRS1=False))
    kept, pairs = fetch(tmp_path, monkeypatch, 'F290LP;G395M')
    assert kept.rows == [[0, 2900, 5200]] and kept.labels == ['JWST NIRSPEC/SLIT F290LP;G395M'] and [i for i, _ in pairs] == [0]
    curve = pd.read_csv(pairs[0][1])
    assert list(curve.columns) == ['Time', 'Flux', 'Flux err'] and len(curve) == 69 and curve.Flux.median() == pytest.approx(1) and curve.Time.is_monotonic_increasing
    assert curve.Time.iloc[0] == pytest.approx(real().time[0] + 2400000.5, abs=1e-9)
    said = ' '.join(capsys.readouterr().out.split())
    assert "o: NRS1 white-light flux summed from the spectra, as that of MAST is unusable: 35 channels, 6 left out, 2900 to 5200 nm" in said
    files = [p for p in tmp_path.rglob('*') if p.is_file()]
    assert server.files == {'?uri=mast%3Ao_x1dints.fits'}
    assert len(files) == 1 and files[0].stat().st_size < 10000          # criterion 7: the light curve and nothing of the spectra


def test_the_bad_detector_of_g395h_becomes_a_second_filter_beside_the_good_one(tmp_path, monkeypatch, capsys, server):
    on_mast(monkeypatch, server, table(NRS1=False, NRS2=True))
    kept, pairs = fetch(tmp_path, monkeypatch, 'F290LP;G395H')
    assert kept.rows == [[0, 2725, 3716], [1, 3829, 5172]] and kept.labels == ['JWST NIRSPEC/SLIT F290LP;G395H NRS1', 'JWST NIRSPEC/SLIT F290LP;G395H NRS2']
    folders = {pathlib.Path(csv).parent for _, csv in pairs}
    assert len(folders) == 2            # the curves are cut beside their file, under the same names
    assert [len(pd.read_csv(csv)) for _, csv in pairs] == [69, 60] and 'only NRS2' not in capsys.readouterr().out


def test_good_curves_never_touch_the_spectra(tmp_path, monkeypatch, server):
    on_mast(monkeypatch, server, table(NRS1=True, NRS2=True))
    kept, pairs = fetch(tmp_path, monkeypatch, 'F170LP;G235H')
    assert len(pairs) == 1 and kept.rows == [[0, 1700, 3100]] and server.asked == []


@pytest.mark.parametrize('why', ['server', 'none', 'noise'])
def test_a_failure_of_the_spectra_costs_nothing_that_worked_before(tmp_path, monkeypatch, capsys, server, why):
    on_mast(monkeypatch, server, table(NRS1=False, NRS2=True), spectra=why != 'none')
    server.whole = why == 'server'
    if why == 'noise':
        monkeypatch.setattr(js, 'white_light', lambda s, band: js.WhiteLight(s.time, np.tile([1., 2.], 40)[:len(s.time)], s.time * 0 + 1, 1, 1))
    kept, pairs = fetch(tmp_path, monkeypatch, 'F290LP;G395H')
    said = ' '.join(capsys.readouterr().out.split())
    assert kept.rows == [[0, 3829, 5172]] and len(pairs) == 1
    assert 'only NRS2 has usable white-light flux; its curve is used, 3829 to 5172 nm. The other could not be made from the spectra: ' in said


def test_nothing_usable_is_said_with_both_reasons(tmp_path, monkeypatch, capsys, server):
    on_mast(monkeypatch, server, table(NRS1=False), spectra=False)
    _, pairs = fetch(tmp_path, monkeypatch, 'F290LP;G395M')
    said = ' '.join(capsys.readouterr().out.split())
    assert pairs == [] and 'Could not retrieve o: Every detector (NRS1)' in said and 'Its spectra do not help: No spectra for o' in said


def test_a_mode_the_sum_was_not_shown_right_for_is_left_as_it_was(tmp_path, monkeypatch, capsys, server):
    """PRISM failed the depth criterion of ADR 0061 and MIRI could not be scored."""
    for instrument, filters in (('NIRSPEC/SLIT', 'CLEAR;PRISM'), ('MIRI/SLITLESS', 'P750L')):
        on_mast(monkeypatch, server, table(NRS1=False))
        with pytest.raises(ValueError, match='was not shown to be right for'):
            jwst.jwst_curves('o', instrument, filters, str(tmp_path))
    assert server.asked == []
