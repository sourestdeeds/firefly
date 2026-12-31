"""
JWST white-light curves from MAST.

Produces the same 'Time, Flux, Flux err' csv layout as the TESS mission.

Notes from probing MAST (WASP-39 b, programs 1366 / 2783 / 5634 / 8017):
  * Stage-3 TSO observations ('..._t001_...', calib_level 3) carry a small
    '*_whtlt.ecsv' white-light curve next to the huge '*_x1dints.fits'.
  * whtlt columns: MJD_UTC, BJD_TDB (both MJD-style, i.e. JD - 2400000.5) and
    whitelight_flux (NIRISS/SOSS has one column per spectral order).
  * There are NO flux uncertainties in the file, so they are estimated here.
  * The flux of NIRSpec's detector NRS1 is unusable in every G395M and G395H file:
    it is then summed here from the x1dints spectra (jwst_spectra.py, ADR 0061).
  * Target names are inconsistent ('WASP-39' vs 'WASP-39b').
"""
import os
from collections import namedtuple

import numpy as np
from astropy.table import Table
from astropy.time import Time
from astroquery.mast import Observations as obs
from pandas import DataFrame
from tabulate import tabulate

from ..console import jwst_found_line, quiet_astroquery, quiet_progress_bars, say, waiting
from ..utils.retry import asked
from . import jwst_spectra
from .base import Mission, scatter
from .targets import host_star, observations_of

# Approximate bandpasses (nm) per JWST time-series mode, used as boxcar
# filters for TransitFit's limb darkening. (instrument substring,
# filters substring, low, high)
_JWST_BANDPASS = [
    ('NIRISS', 'GR700XD', 600, 2800),
    ('NIRCAM', 'F322W2', 2400, 4000),
    ('NIRCAM', 'F444W', 3880, 4990),
    ('NIRCAM', 'F356W', 3136, 3981),
    ('NIRSPEC', 'PRISM', 600, 5300),
    ('NIRSPEC', 'G395H', 2900, 5200),
    ('NIRSPEC', 'G235H', 1700, 3100),
    ('NIRSPEC', 'G395M', 2900, 5200),      # the medium gratings cover what the high ones do (JDox, NIRSpec Dispersers and Filters, Table 2)
    ('NIRSPEC', 'G235M', 1700, 3100),
    ('NIRSPEC', 'G140H', 1000, 1800),
    ('MIRI', 'P750L', 5000, 12000),
]


# The band (nm) of one NIRSpec detector on its own, for the gratings whose spectrum falls on two: (filters substring, detector) -> (low, high).
# G395H: Alderson et al. 2022, arXiv:2211.10488 (3.829 to 5.172 microns on NRS2, 2.725 to 3.716 on NRS1), who fit the two as separate curves too
_DETECTOR_BAND = {('G395H', 'NRS1'): (2725, 3716), ('G395H', 'NRS2'): (3829, 5172)}


def _detector_band(filters, detectors):
    '''(low, high) in nm of the one detector in `detectors` for the mode `filters`, or None if it is not known or there is not exactly one.'''
    if len(detectors) != 1:
        return None
    return next((band for (grating, detector), band in _DETECTOR_BAND.items() if grating in str(filters).upper() and detector == detectors[0]), None)


# The modes in which a curve summed from the spectra was shown to agree with a good ready-made one, or with the depth expected (ADR 0061), by a text in the filters.
# Not PRISM, whose depth was 1.7% from MAST's (as the ADR says, for the outliers in MAST's curve), nor MIRI, where nothing could be compared.
_SUMMED = ('GR700XD', 'GRISMR', 'G395H', 'G395M', 'G235H', 'G140H')

# One white-light curve of an observation: its csv, the one NIRSpec detector it is from ([] for the whole mode), its band (nm) and what to tell the user about it ('' for nothing)
JwstCurve = namedtuple('JwstCurve', 'csv detectors band note')


def _bandpass(instrument, filters):
    '''
    (low, high) wavelength in nm for an instrument mode, or None if unknown.
    `instrument` and `filters` are matched as upper-case substrings against
    _JWST_BANDPASS.
    '''
    for inst, filt, lo, hi in _JWST_BANDPASS:
        if inst in str(instrument).upper() and filt in str(filters).upper():
            return lo, hi
    return None


def jwst_search(exoplanet):
    '''
    List public stage-3 JWST time-series observations for a target.

    `exoplanet` is the planet name. Its host star is found by position and by
    name (ADR 0056). Returns a DataFrame sorted by obs_id with the columns obs_id,
    target_name, instrument_name, filters, t_exptime, t_obs_release,
    proposal_id and a boolean `public` (proprietary observations, with
    t_obs_release in the future, cannot be downloaded). If MAST returns
    nothing the empty result is returned as it is, without those columns.
    '''
    res = observations_of(host_star(exoplanet), obs.query_criteria, obs_collection='JWST', dataproduct_type='timeseries', calib_level=3)
    if res.empty:
        return res
    now = Time.now().mjd
    res['public'] = res['t_obs_release'] <= now
    cols = ['obs_id', 'target_name', 'instrument_name', 'filters',
            't_exptime', 't_obs_release', 'proposal_id', 'public']
    return res[cols].sort_values('obs_id').reset_index(drop=True)


def _print_jwst_products(exoplanet, found):
    '''
    Print the JWST observations that will be fitted, like the TESS table.
    `exoplanet` is the planet name and `found` the DataFrame from
    jwst_search.
    '''
    say(jwst_found_line(exoplanet, found))
    if len(found) < 2:
        return
    show = found[['obs_id', 'target_name', 'instrument_name', 'filters',
                  'proposal_id']].rename(columns={
        'obs_id': 'Product', 'target_name': 'Target',
        'instrument_name': 'Instrument', 'filters': 'Filters',
        'proposal_id': 'Proposal'})
    show['Mission'] = 'JWST'
    say(tabulate(show, tablefmt='psql', showindex=False, headers='keys'))


def _unusable_flux(x):
    '''
    True if the white-light flux `x` cannot be a real light curve: nothing finite, a non-positive median, or a
    point-to-point scatter above 5% of the median. One NIRSpec NRS1 product (WASP-43 b, programme 1224) is
    negative with +-100% scatter.
    '''
    x = x[np.isfinite(x)]
    med = np.median(x) if len(x) else 0.
    scatter = (1.4826 * np.median(np.abs(np.diff(x) - np.median(np.diff(x))))
               / np.sqrt(2) / abs(med)) if med else np.inf
    return not len(x) or med <= 0 or scatter > 0.05


def _read_whtlt(t, order=1):
    '''
    Return (BJD_TDB - 2400000.5, flux, detectors) from a white-light table; `detectors` is the list of those used if only some of them could be, else [].

    Three layouts have been seen on MAST: a single `whitelight_flux` column
    (NIRCam, MIRI), one column per spectral order
    (`whitelight_flux_order_N`, NIRISS/SOSS), and one set of columns per
    detector (`BJD_TDB_NRS1`, `whitelight_flux_NRS1`, ... for NIRSpec). For
    the last, the detectors are summed over the integrations where they are
    all finite, since together they cover the whole grating bandpass. A detector
    whose flux is unusable is left out (NRS1 in every G395H product read, 2026-12-22).

    `t` is the astropy Table and `order` the NIRISS/SOSS spectral order.

    Raises
    ------
    KeyError
        If there is no BJD_TDB column of any layout.
    ValueError
        If the flux (of every detector, or of a single-column table) fails the sanity
        check (non-positive median or scatter above 5%).
    '''
    names = t.colnames
    if 'BJD_TDB' in names:
        fcol = f'whitelight_flux_order_{order}'
        fcol = fcol if fcol in names else 'whitelight_flux'
        flux = np.asarray(t[fcol], dtype=float)
        if _unusable_flux(flux):
            raise ValueError(f'The white-light flux ({fcol}) is unusable, as its median is not positive or its scatter is above 5%, so this observation is skipped.')
        return np.asarray(t['BJD_TDB'], dtype=float), flux, []
    dets = sorted(n[len('BJD_TDB_'):] for n in names if n.startswith('BJD_TDB_'))
    if not dets:
        raise KeyError(f'No BJD_TDB column in white-light table: {names}')
    bad = []
    for d in dets:
        if _unusable_flux(np.asarray(t[f'whitelight_flux_{d}'], dtype=float)):
            bad.append(d)
    if len(bad) == len(dets):
        raise ValueError(f'Every detector ({", ".join(dets)}) has unusable white-light flux, as its median is not positive or its scatter is above 5%, so this observation is skipped.')
    dets = [d for d in dets if d not in bad]
    times = np.vstack([np.asarray(t[f'BJD_TDB_{d}'], dtype=float) for d in dets])
    fluxes = np.vstack([np.asarray(t[f'whitelight_flux_{d}'], dtype=float)
                        for d in dets])
    ok = np.isfinite(times).all(axis=0) & np.isfinite(fluxes).all(axis=0)
    return (np.where(ok, times.mean(axis=0), np.nan),
            np.where(ok, fluxes.sum(axis=0), np.nan), dets if bad else [])


def jwst_whitelight(obs_id, out_dir='firefly_runs/jwst', order=1):
    '''
    Download one observation's white-light curve and write
    {out_dir}/{obs_id}/{obs_id}.csv with columns Time, Flux, Flux err.

    Time is BJD_TDB (JD). Flux is divided by its median. Flux err is ESTIMATED
    from the point-to-point scatter, since MAST does not provide one. `order`
    selects the NIRISS/SOSS spectral order (ignored for single-column files).
    `obs_id` is the MAST observation id and `out_dir` the download folder.
    Returns (the csv path, the detectors used if only some of them could be, else []).

    Raises
    ------
    FileNotFoundError
        If the observation has no white-light product.
    KeyError, ValueError
        From _read_whtlt, for an unrecognised layout or an unusable detector.
    '''
    o = asked(obs.query_criteria, obs_collection='JWST', obs_id=obs_id)
    products = asked(obs.get_product_list, o)
    keep = [f.endswith('_whtlt.ecsv') for f in products['productFilename']]
    if not any(keep):
        raise FileNotFoundError(f'No white-light product for {obs_id}')
    with waiting(f'Downloading the white-light curve of {obs_id}'), quiet_astroquery(), quiet_progress_bars():
        dl = obs.download_products(products[keep], download_dir=out_dir)
    t = Table.read(dl['Local Path'][0])
    time, flux, detectors = _read_whtlt(t, order)
    time = time + 2400000.5
    good = np.isfinite(time) & np.isfinite(flux)
    time, flux = time[good], flux[good]
    # Normalise by the median so the flux is ~1 like the TESS curves.
    flux = flux / np.median(flux)
    # sigma ~ MAD of successive differences / sqrt(2) (robust to the transit)
    sigma = 1.4826 * np.median(np.abs(np.diff(flux) -
                                      np.median(np.diff(flux)))) / np.sqrt(2)
    return _write_curve(f'{out_dir}/{obs_id}/{obs_id}.csv', time, flux, np.full_like(flux, sigma)), detectors


def _write_curve(csv, time, flux, error):
    '''Write a curve (JD, flux of about 1 and its error) to the path `csv`, whose folder is made. Returns the path.'''
    os.makedirs(os.path.dirname(csv), exist_ok=True)
    DataFrame({'Time': time, 'Flux': flux, 'Flux err': error}).to_csv(csv, index=False, na_rep='nan')
    return csv


def curves_from_spectra(obs_id, instrument, filters, out_dir='firefly_runs/jwst', order=1, without=()):
    '''
    The white-light curves of an observation summed from its stage 3 spectra (ADR 0061), a list of JwstCurve: one for each detector, or one in the
    band of the mode if there is one detector.

    Only the light curve reaches the disk ({out_dir}/{obs_id}_{detector}/, a folder each because the curves are cut beside their file). `instrument` and `filters`
    name the mode, `order` is the NIRISS/SOSS spectral order, and `without` the detectors that are not wanted, because their ready-made curve is good.

    Raises FileNotFoundError if the observation has no spectra, ValueError if they give no usable curve or the mode is not in _SUMMED, and requests' errors if they cannot be read.
    '''
    if not any(mode in str(filters).upper() for mode in _SUMMED):
        raise ValueError(f'summing them was not shown to be right for {instrument} {filters}')
    products = asked(obs.get_product_list, asked(obs.query_criteria, obs_collection='JWST', obs_id=obs_id))
    uris = [str(uri) for name, uri in zip(products['productFilename'], products['dataURI']) if name == f'{obs_id}_x1dints.fits']
    if not uris:
        raise FileNotFoundError(f'No spectra for {obs_id}')
    wanted = [d for d in ('NRS1', 'NRS2') if d not in without] if without else None
    with waiting(f'Reading the spectra of {obs_id}'):
        spectra = jwst_spectra.read_spectra(jwst_spectra.RemoteFile(jwst_spectra.MAST_FILE, {'uri': uris[0]}), order, wanted)
    curves, reasons = [], []
    whole = len(spectra) == 1 and not without
    for detector in sorted(spectra):
        detectors = [] if whole else [detector]
        band = _bandpass(instrument, filters) if whole else _detector_band(filters, detectors)
        try:
            if band is None:
                raise ValueError(f'its bandpass in {filters} is not known')
            made = jwst_spectra.white_light(spectra[detector], band)
            good = np.isfinite(made.time) & np.isfinite(made.flux)
            if _unusable_flux(made.flux[good]):
                raise ValueError('the sum of its good channels is no light curve (non-positive median or scatter above 5%)')
        except ValueError as e:
            reasons.append(f'{detector}: {e}' if detector else str(e))
            continue
        middle = np.median(made.flux[good])
        flux = made.flux[good] / middle
        error, stated = jwst_spectra.flux_error(flux, made.error[good] / middle)
        name = '_'.join((obs_id, *([detector] if detector else ['spectra'])))
        csv = _write_curve(f'{out_dir}/{name}/{name}.csv', made.time[good] + 2400000.5, flux, error)
        curves.append(JwstCurve(csv, detectors, band, (f"{detector + ' ' if detector else ''}white-light flux summed from the spectra, as that of MAST is unusable: {made.channels} channels, {made.left_out} left out, {band[0]} to "
                      f"{band[1]} nm, with errors {'from the pipeline' if stated else 'estimated from the scatter'}.")))
    if not curves:
        raise ValueError('; '.join(reasons))
    return curves


def jwst_curves(obs_id, instrument, filters, out_dir='firefly_runs/jwst', order=1):
    '''
    Every white-light curve that one observation gives, a list of JwstCurve: MAST's ready-made one, and one summed here from the spectra for what of it is
    unusable (the whole of it, or one detector). The arguments are those of `curves_from_spectra`.

    Raises ValueError, with both reasons, if there is none.
    '''
    try:
        csv, detectors = jwst_whitelight(obs_id, out_dir, order)
    except (FileNotFoundError, KeyError, ValueError) as unusable:
        try:
            return curves_from_spectra(obs_id, instrument, filters, out_dir, order)
        except Exception as e:
            raise ValueError(f'{unusable} Its spectra do not help: {e}') from e
    if not detectors:
        return [JwstCurve(csv, [], _bandpass(instrument, filters), '')]
    curves, reason = [], ''
    try:
        curves = curves_from_spectra(obs_id, instrument, filters, out_dir, order, without=detectors)
    except Exception as e:
        reason = f' The other could not be made from the spectra: {e}'
    band = _detector_band(filters, detectors)
    if band is not None:
        curves.append(JwstCurve(csv, detectors, band, f'only {detectors[0]} has usable white-light flux; its curve is used, {band[0]} to {band[1]} nm.{reason}' if reason else ''))
    if not curves:
        raise ValueError(f'only {", ".join(detectors)} has usable white-light flux, and its bandpass in {filters} is not known')
    return curves


def download_failed(error):
    '''
    Whether an observation was left out because MAST did not deliver it, rather than for what is in it. Our own refusals are ValueError, KeyError and FileNotFoundError; anything else, also as
    the cause of one of these, came from the download.
    '''
    while error is not None:
        if not isinstance(error, (ValueError, KeyError, FileNotFoundError)):
            return True
        error = error.__cause__ or error.__context__
    return False


class JwstMission(Mission):
    '''Every public observation with a known bandpass, one filter per mode.'''

    name = 'jwst'
    ldtk_multiplier = 10.0
    jumps = True
    outliers = True

    def __init__(self, exoplanet, exo_folder, instruments=None):
        '''instruments optionally limits the fit, e.g. ["NIRISS"].'''
        super().__init__(exoplanet, exo_folder)
        self.instruments = instruments

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''
        Take the instrument restriction from the run settings. `exoplanet`
        and `exo_folder` are as for Mission; `config` is the FitConfig, whose
        jwst_instruments is used.
        '''
        return cls(exoplanet, exo_folder, config.jwst_instruments)

    def observations(self):
        '''
        The public observations to use, or None if MAST has none at all.

        Returns the jwst_search DataFrame, cut to public observations and, if
        `instruments` was given, to those instruments (it may then be empty).
        '''
        found = jwst_search(self.exoplanet)
        if found.empty:
            print(f'No JWST time-series observations found for {self.exoplanet}.')
            return None
        hidden = found[~found['public']]
        if len(hidden):
            print(f'Skipping {len(hidden)} JWST observation(s) which are not yet public.')
        found = found[found['public']]
        if self.instruments:
            wanted = [w.upper() for w in self.instruments]
            found = found[found['instrument_name'].str.upper().apply(
                lambda n: any(w in n for w in wanted))]
        _print_jwst_products(self.exoplanet, found)
        return found

    def fetch(self, filters):
        '''
        Yield (filter index, csv path) for each curve of each usable observation (`jwst_curves`),
        registering its filter in `filters` (a FilterSet). One that cannot be retrieved, or
        has no known bandpass, is reported and skipped.
        '''
        found = self.observations()
        if found is None:
            return
        used = []
        for _, row in found.iterrows():
            band = _bandpass(row['instrument_name'], row['filters'])
            if band is None:
                print(f"No bandpass known for {row['instrument_name']} "
                      f"{row['filters']}; skipping {row['obs_id']}.")
                continue
            try:
                curves = jwst_curves(row['obs_id'], row['instrument_name'], row['filters'], out_dir=f'{self.exo_folder}/jwst')
            except Exception as e:
                print(f"Could not retrieve {row['obs_id']}: {e}")
                if download_failed(e):
                    self.lost = [*self.lost, row['obs_id']]
                continue
            for csv, detectors, band, note in curves:
                if note:
                    print(f"{row['obs_id']}: {note}")
                name = ' '.join((row['instrument_name'], row['filters'], *detectors))
                idx = filters.add((row['instrument_name'], row['filters'], *detectors), *band, f'JWST {name}', self)
                used.append((' '.join((row['obs_id'], *detectors)), scatter(csv)))
                yield idx, csv
        self.report_modes(used)

    def report_modes(self, used):
        '''
        Print each observation that goes into the fit with its point-to-point
        scatter, and warn when more than one observation is combined.
        `used` is a list of (observation id, scatter as a fraction of the flux).
        Returns nothing.
        '''
        if not used:
            return
        print('\nJWST observations used in the fit (point-to-point scatter):')
        for obs_id, sigma in used:
            print(f'  {obs_id}: {sigma:.1e}')
        if len(used) > 1:
            print('Warning: several JWST observations are being fitted together with a shared orbit. If one is of poor quality, as shown by the scatter above, its depth may disagree '
                  'with the others. For WASP-39 b, the PRISM lightcurve has around 50 times the scatter of NIRISS, and an Rp/R* which is around 10% lower. Compare Rp/R* for each '
                  'filter in the results, and use jwst_instruments to leave out any which are doubtful.')
