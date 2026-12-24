"""
CHEOPS light curves from the DACE archive (ADR 0028).

DACE (the Data & Analysis Center for Exoplanets, University of Geneva) holds the public CHEOPS data;
`dace-query` is its client, and in public mode it needs no login. A position search lists every visit
of the target. Each visit has been reduced more than once (a V0200 and a V0300 of the same visit), so
only the newest version of each is used, and the data reduction pipeline's light curve in the default
aperture is fetched. Visits that hold no transit are cut away later, like TESS sectors, so phase curve
and eclipse visits cost a download and nothing else.

The csv holds BJD(TT) (the file says TIMESYS TT; TT and TDB differ by about 2 ms), the flux in electrons
(normalised later by Firefly) and its error. Points are kept with the thresholds that pycheops uses
by default (Maxted et al., arXiv:2111.08828): no South Atlantic Anomaly, temperature, Moon or Sun flag,
an Earth flag of at most 1, a cosmic ray flag of at most 2, and a positive finite flux. The
contamination by neighbours is not subtracted (2.6e-5 of the flux for KELT-11).
"""
import contextlib
import io
import logging
import os
import socket
import time
from contextlib import contextmanager

import numpy as np
from astropy import units as u
from astropy.coordinates import Angle, SkyCoord
from astropy.io import fits
from pandas import DataFrame

from ..console import progress, say, waiting
from ..utils.paths import DATA_DIR
from .base import Mission, archive_position

# The cone searched around the archive position. The NASA positions are at a catalogue epoch and DACE's are
# not, so a star with a large proper motion has moved: GJ 436 is 18.7 arcsec from its NASA position (1 arcsec a
# year), 55 Cnc 8.3. Several stars can be inside, so the nearest target is chosen (nearest_target).
RADIUS_ARCSEC = 60
APERTURE = 'DEFAULT'
SOCKET_TIMEOUT = 120    # s; dace-query sets no timeout of its own and a stalled server would hang a run

# The pycheops defaults for how bad each EVENT digit may be (see lightcurve_frame)
EVENT_MAX = dict(saa=0, temp=0, earth=1, moon=0, sun=0, cr=2)


@contextmanager
def deadline(seconds=SOCKET_TIMEOUT):
    '''Give sockets opened inside the block a timeout, which dace-query's requests calls do not set.'''
    previous = socket.getdefaulttimeout()
    socket.setdefaulttimeout(seconds)
    try:
        yield
    finally:
        socket.setdefaulttimeout(previous)


@contextmanager
def quiet_dace():
    '''
    Hide what dace-query prints and logs: a warning that no .dacerc file was found (public mode is what
    Firefly uses), an INFO line for each download and a "Download done" line. Errors are still raised.
    '''
    with contextlib.redirect_stdout(io.StringIO()):
        previous = logging.root.manager.disable          # not NOTSET: the user may have disabled logging themselves
        logging.disable(logging.WARNING)
        try:
            yield
        finally:
            logging.disable(previous)


def _dace():
    '''The dace_query Cheops class, with a message saying what to install if it is missing.'''
    try:
        with quiet_dace():
            from dace_query.cheops import Cheops
    except ImportError as e:
        raise ImportError("mission='cheops' needs the dace-query package: pip install dace-query") from e
    return Cheops


def visit_table(ra, dec, attempts=3):
    '''
    The CHEOPS visits within RADIUS_ARCSEC of a position, as a DataFrame with at least file_key,
    status_published and db_lc_available, retried `attempts` times. Raises the last error if every attempt
    fails.
    '''
    cheops = _dace()
    for attempt in range(attempts):
        try:
            with deadline(), quiet_dace(), waiting('Asking DACE for the CHEOPS visits'):
                return cheops.query_region(SkyCoord(ra * u.deg, dec * u.deg), Angle(RADIUS_ARCSEC, u.arcsec),
                                           output_format='pandas')
        except Exception as e:
            if attempt == attempts - 1:
                raise
            print(f'DACE query attempt {attempt + 1}/{attempts} failed: {e}')
            time.sleep(5 * (attempt + 1))


def nearest_target(table, ra, dec):
    '''
    The visits of the one target nearest to (ra, dec) in degrees, and its distance in arcsec, from a DACE
    table that has obj_id_catname and obj_pos_coordinates_hms_dms ("ra / dec" in degrees). Returns
    (DataFrame, separation); (the table unchanged, None) if it has no position column, and an empty table
    with None if it is empty.
    '''
    if table is None or not len(table):
        return DataFrame(columns=['file_key']), None
    if 'obj_pos_coordinates_hms_dms' not in table or 'obj_id_catname' not in table:
        return table, None
    pos = table['obj_pos_coordinates_hms_dms'].astype(str).str.split(' / ', expand=True).astype(float)
    coords = SkyCoord(pos[0].values * u.deg, pos[1].values * u.deg)
    sep = coords.separation(SkyCoord(ra * u.deg, dec * u.deg)).arcsec
    nearest = int(np.argmin(sep))
    # the same star is 'KELT-11' in one programme and 'KELT-11b' in another: take every row at its position
    same = coords.separation(coords[nearest]).arcsec < 2.0
    return table[same].reset_index(drop=True), float(sep[nearest])


def newest_versions(table):
    '''
    The published visits with a light curve, one row per visit: the newest of the versions (V0200, V0300)
    that DACE keeps of the same visit. `table` is a DataFrame from visit_table. Returns a DataFrame sorted by
    file key; empty if there are none.
    '''
    if table is None or not len(table):
        return DataFrame(columns=['file_key'])
    # a missing value is not a yes (NaN would count as True after astype(bool))
    published, has_curve = (table[c].eq(True) for c in ('status_published', 'db_lc_available'))
    usable = table[published & has_curve].copy()
    usable['visit'] = usable['file_key'].str.replace(r'_V\d{4}$', '', regex=True)
    usable['version'] = usable['file_key'].str.extract(r'_V(\d{4})$')[0].astype(float)
    newest = usable.sort_values('version').drop_duplicates('visit', keep='last')
    return newest.sort_values('file_key').reset_index(drop=True)


def download(file_key, folder, attempts=3):
    '''
    Fetch the pipeline light curve of one visit (file_key, as DACE names it) into `folder` and return its
    path. Retried `attempts` times; raises the last error if every attempt fails.
    '''
    cheops = _dace()
    os.makedirs(folder, exist_ok=True)
    name = f'{file_key}-{APERTURE}.fits'
    for attempt in range(attempts):
        try:
            with deadline(), quiet_dace():
                cheops.download(filters={'file_key': {'equal': [file_key]}}, file_type='lightcurves',
                                aperture=APERTURE, output_directory=folder, output_filename=name)
            path = os.path.join(folder, name)
            if os.path.getsize(path) > 0:
                return path
            raise RuntimeError(f'DACE gave an empty file for {file_key}.')
        except Exception as e:
            if attempt == attempts - 1:
                raise
            print(f'DACE download attempt {attempt + 1}/{attempts} failed for {file_key}: {e}')
            time.sleep(5 * (attempt + 1))


def event_ok(event):
    '''
    Which points the EVENT flags allow, for the pycheops default limits in EVENT_MAX. EVENT is a decimal
    number whose digits, from the last, are the SAA, temperature, Earth, Moon and Sun flags, and above them
    the cosmic ray flag (CHEOPS Observers Manual, as pycheops reads it). `event` is an integer array; returns
    a boolean array.
    '''
    event = np.asarray(event, dtype=np.int64)
    parts = dict(saa=event % 10, temp=(event % 100) // 10, earth=(event % 1000) // 100,
                 moon=(event % 10000) // 1000, sun=(event % 100000) // 10000, cr=event // 100000)
    ok = np.ones(len(event), bool)
    for name, value in parts.items():
        ok &= value <= EVENT_MAX[name]
    return ok


def lightcurve_frame(hdul):
    '''
    The usable points of one CHEOPS light curve file (an astropy HDUList) as a DataFrame with Time (BJD),
    Flux (electrons) and Flux err. Raises ValueError if the file does not say its time system is TT, which is
    the only one this reads, or has no BJD_TIME column.
    '''
    head = hdul[1].header
    if str(head.get('TIMESYS', '')).strip() != 'TT' or 'BJD_TIME' not in hdul[1].columns.names:
        raise ValueError('The CHEOPS light curve is not BJD in TT (TIMESYS TT and a BJD_TIME column), '
                         'so its time system is unknown.')
    data = hdul[1].data
    frame = DataFrame({'Time': np.asarray(data['BJD_TIME'], float), 'Flux': np.asarray(data['FLUX'], float),
                       'Flux err': np.asarray(data['FLUXERR'], float)})
    keep = event_ok(data['EVENT']) & np.isfinite(frame).all(axis=1) & (frame['Flux'] > 0)
    return frame[keep].reset_index(drop=True)


class CheopsMission(Mission):
    '''
    CHEOPS visits from DACE, one filter (the CHEOPS response, 0.9 to 1.0 around 400 to 1000 nm). The
    detrending is TransitFit's time polynomial. Roll-angle terms are left out: in the one transit visit
    checked (KELT-11, 2020-03-09) fitting them to the out-of-transit flux changed the scatter from 308 to 307
    ppm, with amplitudes below 35 ppm, so they would add free parameters and no information there (ADR 0028;
    a fainter target may differ).
    '''
    name = 'cheops'
    label = 'CHEOPS'
    outliers = True
    slow_noise = True

    def __init__(self, exoplanet, exo_folder, ra=None, dec=None):
        '''ra and dec (deg) override the archive position of the planet.'''
        super().__init__(exoplanet, exo_folder)
        self.ra = ra
        self.dec = dec

    def filter_file(self):
        '''Path of the CHEOPS transmission curve.'''
        return f'{DATA_DIR}/Filters/CHEOPS_filter.csv'

    def fetch(self, filters):
        '''Register the CHEOPS filter and yield (filter index, csv path) for each visit.'''
        idx = filters.add(self.label, self.filter_file(), '', self.label, self)
        ra, dec = archive_position(self.exoplanet, self.ra, self.dec)
        found, separation = nearest_target(visit_table(ra, dec), ra, dec)
        visits = newest_versions(found)
        if not len(visits):
            say(f'DACE has no public CHEOPS light curves for {self.exoplanet}.')
            return
        say(f'CHEOPS: {len(visits)} visits of {self.exoplanet}, newest version of each'
            + (f', {separation:.1f} arcsec from the archive position.' if separation is not None else '.'))
        with progress('Reading the CHEOPS light curves') as tick:
            for n, key in enumerate(visits['file_key'], 1):
                tick(f'{n} of {len(visits)}, {key}: downloading')
                path = download(key, f'{self.exo_folder}/cheops_raw')
                with fits.open(path) as hdul:
                    frame = lightcurve_frame(hdul)
                folder = f'{self.exo_folder}/mastDownload/{key}'
                os.makedirs(folder, exist_ok=True)
                csv = f'{folder}/{key}.csv'
                frame.to_csv(csv, index=False, na_rep='nan')
                tick(f'{n} of {len(visits)}, {key}: saved')
                yield idx, f'{os.getcwd()}/{csv}'
