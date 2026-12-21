"""
Kepler and K2 light curves from MAST (ADR 0028).

Kepler: one tar file per target holds the long cadence (`llc`) and short cadence (`slc`) FITS files
of every quarter. K2: one FITS file per campaign. Both give PDCSAP flux, which is quality masked,
turned into BJD(TDB) with the reference time in each file's own header, and written as the usual
Time, Flux, Flux err csv, one folder per quarter or campaign. Long cadence curves are modelled as
integrated over their exposure (firefly/supersample.py).
"""
import io
import os
import tarfile
import time

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astroquery.mast import Observations as obs
from pandas import DataFrame, concat

from ..console import say, waiting
from .. import supersample
from ..utils.paths import DATA_DIR
from .base import Mission, archive_position

MAST_FILE = 'https://mast.stsci.edu/api/v0.1/Download/file/?uri='
RADIUS = 0.006          # deg (22 arcsec), the cone searched around the archive position; the nearest target is kept


def _get(url, attempts=5):
    '''
    The bytes at a url, with bounded retries. Raises RuntimeError with the last error if every
    attempt fails.
    '''
    last = None
    for attempt in range(attempts):
        try:
            r = requests.get(url, timeout=(10, 600))
            r.raise_for_status()
            return r.content
        except Exception as e:
            last = e
            print(f'Download attempt {attempt + 1}/{attempts} failed for {url}: {last}')
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f'Could not download {url}: {last}')


def exposure_days(hdul):
    '''
    The time the detector collected light for each point of a Kepler or K2 file, in days: INT_TIME
    (one integration, s) times NUM_FRM (integrations summed), from the file's own header. About 0.92
    of the cadence, the rest being readout (the header's DEADC). Raises ValueError if either is missing.
    '''
    head = hdul[1].header
    if 'INT_TIME' not in head or 'NUM_FRM' not in head:
        raise ValueError('The light curve header has no INT_TIME and NUM_FRM, so its exposure is unknown.')
    return float(head['INT_TIME']) * int(head['NUM_FRM']) / 86400.


def lightcurve_frame(hdul, flux='PDCSAP_FLUX'):
    '''
    The usable points of one Kepler or K2 light curve FITS file (an astropy HDUList) as a
    DataFrame with Time (BJD, TDB), Flux and Flux err.

    The time is TIME plus BJDREFI plus BJDREFF read from the file's own header, never an assumed
    offset. Points are dropped if SAP_QUALITY is not 0, or the time, flux or error is not finite.
    Raises ValueError if the header has no reference time or the flux column is missing.
    '''
    head = hdul[1].header
    if 'BJDREFI' not in head:
        raise ValueError('The light curve has no BJDREFI in its header, so its time system is unknown.')
    ref = head['BJDREFI'] + head.get('BJDREFF', 0.)
    data = hdul[1].data
    if flux not in data.columns.names:
        raise ValueError(f'The light curve has no {flux} column.')
    frame = DataFrame({'Time': np.asarray(data['TIME'], float) + ref,
                       'Flux': np.asarray(data[flux], float),
                       'Flux err': np.asarray(data[flux + '_ERR'], float),
                       'quality': np.asarray(data['SAP_QUALITY'], dtype=np.int64)})
    keep = (frame['quality'] == 0) & np.isfinite(frame[['Time', 'Flux', 'Flux err']]).all(axis=1)
    return frame[keep].drop(columns='quality').reset_index(drop=True)


class _KeplerFamily(Mission):
    '''What Kepler and K2 share: the position search and the csv writing.'''

    label = None            # filter label
    project = None          # MAST project
    provenance = None       # the MAST provenance of the mission's own light curves (not HLSPs)
    response = 'Kepler'     # which transmission file; K2 uses the Kepler detector
    attempts = 5

    def __init__(self, exoplanet, exo_folder, ra=None, dec=None):
        '''ra and dec (deg) override the archive position of the planet.'''
        super().__init__(exoplanet, exo_folder)
        self.ra = ra
        self.dec = dec

    def position(self):
        '''(ra, dec) in degrees of the planet's host, from the NASA archive unless given.'''
        return archive_position(self.exoplanet, self.ra, self.dec)

    def search(self):
        '''
        The MAST time series of this mission nearest to the planet's host, as a DataFrame (empty if
        there are none). Only the nearest target is kept, since the cone can hold neighbours.
        '''
        ra, dec = self.position()
        for attempt in range(self.attempts):
            try:
                with waiting(f'Asking MAST for the {self.label} light curves'):
                    table = obs.query_criteria(coordinates=SkyCoord(ra * u.deg, dec * u.deg),
                                               radius=f'{RADIUS} deg', project=self.project,
                                               dataproduct_type='timeseries')
                break
            except Exception as e:
                if attempt == self.attempts - 1:
                    raise
                print(f'MAST query attempt {attempt + 1}/{self.attempts} failed: {e}')
                time.sleep(5 * (attempt + 1))
        found = table.to_pandas()
        found = found[found['provenance_name'] == self.provenance].reset_index(drop=True)
        if not len(found):
            return found
        sep = SkyCoord(found['s_ra'].values * u.deg, found['s_dec'].values * u.deg).separation(
            SkyCoord(ra * u.deg, dec * u.deg)).arcsec
        found['separation'] = sep
        nearest = found.loc[found['separation'].idxmin(), 'target_name']
        return found[found['target_name'] == nearest].reset_index(drop=True)

    def note_exposure(self, hdul):
        '''
        Record the exposure of this file as the mission's, if it needs smearing. Raises ValueError if
        two files of one filter disagree, which TransitFit could not model.
        '''
        exposure = exposure_days(hdul)
        if self.exposure is not None and abs(self.exposure - exposure) > 1e-7:
            raise ValueError(f'{self.label} files with different exposures ({self.exposure}, {exposure} d) '
                             'cannot share one filter.')
        self.exposure = exposure if exposure > supersample.MIN_EXPOSURE else None

    def save(self, frame, name):
        '''Write `frame` as <run folder>/<name>/<name>.csv and return the absolute path.'''
        folder = f'{self.exo_folder}/mastDownload/{name}'
        os.makedirs(folder, exist_ok=True)
        csv = f'{folder}/{name}.csv'
        frame.to_csv(csv, index=False, na_rep='nan')
        return f'{os.getcwd()}/{csv}'

    def filter_file(self):
        '''Path of this mission's transmission curve.'''
        return f'{DATA_DIR}/Filters/{self.response}_filter.csv'


class KeplerMission(_KeplerFamily):
    '''
    Kepler light curves, one filter, all of one cadence: long (about 29.4 min, every quarter, the
    default) or short (about 59 s, only the quarters that have it). Mixing them would put two exposures
    in one TransitFit filter. Long cadence is modelled as integrated over its exposure, taken from each
    file's header as INT_TIME times NUM_FRM (firefly/supersample.py).
    '''
    name = 'kepler'
    label = 'Kepler'
    project = 'Kepler'
    provenance = 'Kepler'

    def __init__(self, exoplanet, exo_folder, ra=None, dec=None, cadence='long'):
        '''cadence is "long" or "short".'''
        super().__init__(exoplanet, exo_folder, ra, dec)
        if cadence not in ('short', 'long'):
            raise ValueError("kepler_cadence must be 'short' or 'long'.")
        self.cadence = cadence

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''Built from the run settings: only `kepler_cadence` is used.'''
        return cls(exoplanet, exo_folder, cadence=config.kepler_cadence)

    def quarters(self, members):
        '''
        {quarter: ([member names], cadence)} for the files of the chosen cadence. `members` is a dict of
        name -> FITS bytes; the quarter comes from the file's header. A quarter can have several files
        (short cadence comes as one per month, three per quarter), so all of them are kept, by name.
        '''
        picked = {}
        for fname, blob in sorted(members.items()):
            kind = 'short' if fname.endswith('_slc.fits') else 'long' if fname.endswith('_llc.fits') else None
            if kind != self.cadence:
                continue
            with fits.open(io.BytesIO(blob)) as hdul:
                q = hdul[0].header['QUARTER']
            picked.setdefault(q, ([], kind))[0].append(fname)
        return picked

    def fetch(self, filters):
        '''Register the Kepler filter and yield (filter index, csv path) per quarter.'''
        idx = filters.add(self.label, self.filter_file(), '', self.label, self)
        found = self.search()
        tars = found[found['dataURL'].str.endswith('.tar')]
        if not len(tars):
            say(f'MAST has no Kepler light curves for {self.exoplanet}.')
            return
        members = {}
        for url in tars['dataURL']:
            with tarfile.open(fileobj=io.BytesIO(_get(url))) as tar:
                for m in tar.getmembers():
                    if m.isfile() and m.name.endswith(('_llc.fits', '_slc.fits')):
                        members[os.path.basename(m.name)] = tar.extractfile(m).read()
        chosen = self.quarters(members)
        say(f'Kepler: {len(chosen)} quarters of {found["target_name"].iloc[0]} '
            f'({sum(k == "short" for _, k in chosen.values())} short cadence).')
        for q in sorted(chosen):
            names, kind = chosen[q]
            frames = []
            for fname in names:
                with fits.open(io.BytesIO(members[fname])) as hdul:
                    frames.append(lightcurve_frame(hdul))
                    self.note_exposure(hdul)
            frame = concat(frames, ignore_index=True).sort_values('Time', kind='stable').reset_index(drop=True)
            yield idx, self.save(frame, f'kepler_q{q:02d}_{kind}')


K2_WARNING = ("K2 is experimental: this is the Kepler team's PDCSAP product, and Aigrain et al. 2016 (arXiv:1603.09167) report that the PDC "
              "correction alone is not sufficient for K2 (residual systematics from the 6-hour pointing drift). K2SFF and EVEREST are better "
              "corrected but are not read yet; check the folded curves and the fitted jitter (ADR 0028).")


class K2Mission(_KeplerFamily):
    '''
    K2 light curves (the Kepler team's PDCSAP product, one file per campaign), one filter. The
    30 minute cadence needs the exposure smearing of firefly/supersample.py. The community
    products (K2SFF, EVEREST) are listed in the ADR as open and are not used.
    '''
    name = 'k2'
    label = 'K2'
    project = 'K2'
    provenance = 'K2'

    def fetch(self, filters):
        '''Register the K2 filter and yield (filter index, csv path) per campaign.'''
        idx = filters.add(self.label, self.filter_file(), '', self.label, self)
        found = self.search()
        if not len(found):
            say(f'MAST has no K2 light curves for {self.exoplanet}.')
            return
        say(f'K2: {len(found)} campaigns of {found["target_name"].iloc[0]}.')
        say(K2_WARNING)
        for _, row in found.iterrows():
            with fits.open(io.BytesIO(_get(MAST_FILE + row['dataURL']))) as hdul:
                campaign = hdul[0].header.get('CAMPAIGN', row['obs_id'])
                frame = lightcurve_frame(hdul)
                self.note_exposure(hdul)
            yield idx, self.save(frame, f'k2_c{campaign}')
