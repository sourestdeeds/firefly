"""
JWST white-light curves from MAST.

Produces the same 'Time, Flux, Flux err' csv layout as the TESS mission.

Notes from probing MAST (WASP-39 b, programs 1366 / 2783 / 5634 / 8017):
  * Stage-3 TSO observations ('..._t001_...', calib_level 3) carry a small
    '*_whtlt.ecsv' white-light curve next to the huge '*_x1dints.fits'.
  * whtlt columns: MJD_UTC, BJD_TDB (both MJD-style, i.e. JD - 2400000.5) and
    whitelight_flux (NIRISS/SOSS has one column per spectral order).
  * There are NO flux uncertainties in the file, so they are estimated here.
  * Target names are inconsistent ('WASP-39' vs 'WASP-39b').
"""
import os

import numpy as np
from astropy.table import Table
from astropy.time import Time
from astroquery.mast import Observations as obs
from pandas import DataFrame
from tabulate import tabulate

from ..console import jwst_found_line, quiet_astroquery, quiet_progress_bars, say, waiting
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
            raise ValueError(f'The white-light flux ({fcol}) is unusable (non-positive median or scatter above 5%), '
                             'so this observation is skipped.')
        return np.asarray(t['BJD_TDB'], dtype=float), flux, []
    dets = sorted(n[len('BJD_TDB_'):] for n in names if n.startswith('BJD_TDB_'))
    if not dets:
        raise KeyError(f'No BJD_TDB column in white-light table: {names}')
    bad = []
    for d in dets:
        if _unusable_flux(np.asarray(t[f'whitelight_flux_{d}'], dtype=float)):
            bad.append(d)
    if len(bad) == len(dets):
        raise ValueError(f'Every detector ({", ".join(dets)}) has unusable white-light flux (non-positive median or scatter above 5%), so this observation is skipped.')
    dets = [d for d in dets if d not in bad]
    times = np.vstack([np.asarray(t[f'BJD_TDB_{d}'], dtype=float) for d in dets])
    fluxes = np.vstack([np.asarray(t[f'whitelight_flux_{d}'], dtype=float)
                        for d in dets])
    ok = np.isfinite(times).all(axis=0) & np.isfinite(fluxes).all(axis=0)
    return (np.where(ok, times.mean(axis=0), np.nan),
            np.where(ok, fluxes.sum(axis=0), np.nan), dets if bad else [])


def jwst_whitelight(obs_id, out_dir='firefly/jwst', order=1):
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
    o = obs.query_criteria(obs_collection='JWST', obs_id=obs_id)
    products = obs.get_product_list(o)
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
    df = DataFrame({'Time': time, 'Flux': flux,
                    'Flux err': np.full_like(flux, sigma)})
    csv = f'{out_dir}/{obs_id}/{obs_id}.csv'
    os.makedirs(os.path.dirname(csv), exist_ok=True)
    df.to_csv(csv, index=False, na_rep='nan')
    return csv, detectors


class JwstMission(Mission):
    '''Every public observation with a known bandpass, one filter per mode.'''

    name = 'jwst'
    ldtk_multiplier = 10.0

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
            print(f'Skipping {len(hidden)} proprietary JWST observation(s).')
        found = found[found['public']]
        if self.instruments:
            wanted = [w.upper() for w in self.instruments]
            found = found[found['instrument_name'].str.upper().apply(
                lambda n: any(w in n for w in wanted))]
        _print_jwst_products(self.exoplanet, found)
        return found

    def fetch(self, filters):
        '''
        Yield (filter index, csv path) for each usable observation, registering
        its filter in `filters` (a FilterSet). One that cannot be retrieved, or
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
                csv, detectors = jwst_whitelight(row['obs_id'],
                                                 out_dir=f'{self.exo_folder}/jwst')
                if detectors:
                    band = _detector_band(row['filters'], detectors)
                    if band is None:
                        raise ValueError(f'only {", ".join(detectors)} has usable white-light flux, and its bandpass in {row["filters"]} is not known')
                    print(f"{row['obs_id']}: only {detectors[0]} has usable white-light flux; its curve is used, {band[0]} to {band[1]} nm.")
            except Exception as e:
                print(f"Could not retrieve {row['obs_id']}: {e}")
                continue
            name = ' '.join((row['instrument_name'], row['filters'], *detectors))
            idx = filters.add((row['instrument_name'], row['filters'], *detectors), *band, f'JWST {name}', self)
            used.append((row['obs_id'], scatter(csv)))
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
            print('Warning: several JWST observations are fitted together with one set '
                  'of orbital parameters. Their white-light products differ in quality '
                  '(the scatter above); a poor one can give a depth that disagrees with '
                  "the others (for WASP-39 b the PRISM curve's scatter is about 50x "
                  "NIRISS's and its Rp/R* about 10% lower). Check each filter's Rp/R* in "
                  'the results, and restrict the modes with jwst_instruments if one is '
                  'doubtful.')
