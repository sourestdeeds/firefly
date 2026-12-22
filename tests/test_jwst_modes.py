"""Every mode in which MAST holds a public JWST time series has a bandpass (the modes and counts are those of 2026-12-22)."""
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
