"""Every mode in which MAST holds a public JWST time series has a bandpass (the modes and counts are those of 2026-12-22)."""
import json
import os

import pandas as pd
import pytest

from firefly.missions.jwst import _bandpass

MODES = [('NIRISS/SOSS', 'CLEAR;GR700XD'), ('NIRSPEC/SLIT', 'CLEAR;PRISM'), ('NIRSPEC/SLIT', 'F290LP;G395H'), ('MIRI/SLITLESS', 'P750L'), ('NIRCAM/GRISM', 'F322W2;GRISMR'), ('NIRCAM/GRISM', 'F444W;GRISMR'),
         ('NIRSPEC/SLIT', 'F290LP;G395M'), ('NIRSPEC/SLIT', 'F170LP;G235H'), ('NIRSPEC/SLIT', 'F170LP;G235M'), ('NIRCAM/GRISM', 'F356W;GRISMR'), ('NIRSPEC/SLIT', 'F100LP;G140H'), ('MIRI/SLIT', 'P750L')]


@pytest.mark.parametrize('instrument, filters', MODES)
def test_every_mode_on_mast_has_a_bandpass(instrument, filters):
    low, high = _bandpass(instrument, filters)
    assert 500 < low < high < 13000


def test_the_modes_that_were_left_out():
    """STScI, JDox (read 2026-12-22): G395M 2.87 to 5.27 and G235M 1.66 to 3.17 microns, as G395H and G235H; F356W half power at 3.136 and 3.981."""
    assert _bandpass('NIRSPEC/SLIT', 'F290LP;G395M') == _bandpass('NIRSPEC/SLIT', 'F290LP;G395H') and _bandpass('NIRSPEC/SLIT', 'F170LP;G235M') == _bandpass('NIRSPEC/SLIT', 'F170LP;G235H')
    assert _bandpass('NIRCAM/GRISM', 'F356W;GRISMR') == (3136, 3981) and _bandpass('NIRCAM/GRISM', 'F999W;GRISMR') is None


def fetched(monkeypatch, tmp_path, *observations):
    """JwstMission.fetch on (obs_id, filters, what jwst_whitelight gives), with no spectra to fall back on: (labels, rows, csvs)."""
    from firefly.missions import FilterSet, jwst
    csv = tmp_path / 'c.csv'
    pd.DataFrame({'Time': [1., 2., 3.], 'Flux': [1., 1.001, 1.], 'Flux err': 1e-3}).to_csv(csv, index=False)
    given = {o: r for o, _, r in observations}

    def read(obs_id, out_dir, order=1):
        if isinstance(given[obs_id], Exception):
            raise given[obs_id]
        return str(csv), given[obs_id]
    monkeypatch.setattr(jwst, 'jwst_whitelight', read)

    def no_spectra(obs_id, *a, **k):
        raise FileNotFoundError(f'No spectra for {obs_id}')
    monkeypatch.setattr(jwst, 'curves_from_spectra', no_spectra)
    monkeypatch.setattr(jwst.JwstMission, 'observations', lambda self: pd.DataFrame([dict(obs_id=o, instrument_name='NIRSPEC/SLIT', filters=f) for o, f, _ in observations]))
    filters = FilterSet()
    pairs = list(jwst.JwstMission('X b', str(tmp_path)).fetch(filters))
    return filters.labels, filters.rows, [i for i, _ in pairs]


def test_one_good_detector_is_a_filter_of_its_own_with_its_own_band(tmp_path, monkeypatch, capsys):
    """G395H: NRS2 is 3.829 to 5.172 microns (Alderson et al. 2022, arXiv:2211.10488)."""
    labels, rows, used = fetched(monkeypatch, tmp_path, ('a', 'F290LP;G395H', ['NRS2']), ('b', 'F290LP;G395H', []), ('c', 'F290LP;G395H', ['NRS2']))
    assert labels == ['JWST NIRSPEC/SLIT F290LP;G395H NRS2', 'JWST NIRSPEC/SLIT F290LP;G395H'] and used == [0, 1, 0]
    assert rows == [[0, 3829, 5172], [1, 2900, 5200]]
    assert 'a: only NRS2 has usable white-light flux; its curve is used, 3829 to 5172 nm.' in ' '.join(capsys.readouterr().out.split())


def test_a_good_detector_whose_band_is_not_known_is_skipped_and_said(tmp_path, monkeypatch, capsys):
    labels, _, used = fetched(monkeypatch, tmp_path, ('a', 'F170LP;G235H', ['NRS2']), ('b', 'F170LP;G235H', ValueError('Every detector')))
    out = ' '.join(capsys.readouterr().out.split())
    assert used == [] and labels == [] and 'Could not retrieve a: only NRS2 has usable white-light flux, and its bandpass in F170LP;G235H is not known' in out and 'Could not retrieve b: Every detector' in out


class Refused(Exception):
    """What astroquery raises when MAST does not answer (RemoteServiceError) is an Exception of no closer kind."""


def test_an_observation_that_mast_did_not_deliver_is_told_from_one_that_is_no_use():
    from firefly.missions.jwst import download_failed
    assert download_failed(Refused('Request failed')) and download_failed(TimeoutError()) and not download_failed(ValueError('Every detector'))
    assert not download_failed(FileNotFoundError('No white-light product'))
    try:
        try:
            raise Refused('Request failed')
        except Refused as e:
            raise ValueError('Its spectra do not help: Request failed') from e
    except ValueError as e:
        assert download_failed(e)                   # the curve was no use, and the spectra that might have helped did not come


@pytest.mark.parametrize('lost', [1, 2])
def test_a_joint_run_without_part_of_its_data_says_so_before_the_fit_and_beside_the_verdict(tmp_path, monkeypatch, capsys, lost):
    """GJ 3470 b, 26 December 2026: MAST gave none of four observations, and two hours later the fit of TESS alone ended with "no inconsistency found"."""
    from firefly.config import FitConfig
    from firefly.missions import FilterSet, jwst
    from firefly.retrieval import Retrieval
    from firefly.retrieval import checks
    monkeypatch.chdir(tmp_path)
    answers = {'a': Refused('Request failed'), 'b': Refused('Request failed') if lost == 2 else ValueError('Every detector')}

    def curves(obs_id, *a, **k):
        raise answers[obs_id]
    monkeypatch.setattr(jwst, 'jwst_curves', curves)
    monkeypatch.setattr(jwst.JwstMission, 'observations', lambda self: pd.DataFrame([dict(obs_id=o, instrument_name='NIRSPEC/SLIT', filters='F290LP;G395H') for o in 'ab']))
    mission = jwst.JwstMission('X b', str(tmp_path))
    assert list(mission.fetch(FilterSet())) == [] and list(mission.lost) == ['a', 'b'][:lost]
    assert jwst.JwstMission('X b', str(tmp_path)).lost == ()                   # not shared between runs
    config = FitConfig(mission=['tess', 'jwst'])
    config.resolve()
    run = Retrieval('X b', config)
    run.lost = {'JWST': list(mission.lost)}
    os.makedirs(run.exo_folder)
    monkeypatch.setattr(checks.verdict, 'gather', lambda *a, **k: {})
    monkeypatch.setattr(checks.verdict, 'judge', lambda facts: {'grade': checks.verdict.CLEAR, 'reasons': [], 'unchecked': ['x']})
    capsys.readouterr()
    run.show_verdict()
    said = ' '.join(capsys.readouterr().out.split())
    words = 'Warning: 1 JWST observation could not be downloaded and is not included in this fit (a).' if lost == 1 else 'Warning: 2 JWST observations could not be downloaded and are not included in this fit (a, b).'
    assert words in said and said.index('Verdict') < said.index('Warning')
    assert json.load(open(f'{run.exo_folder}/verdict.json'))['not_downloaded'] == {'JWST': ['a', 'b'][:lost]}
