"""
Exoplanet archives: downloading, loading, target lookup and TESS target lists.

`catalog` is the shared ArchiveCatalog. The module settings below are read each
time they are used, so they can be changed at run time.

@author: Stephen Charles
"""
import io
import json
import os
import re
import threading
import time
from datetime import datetime, timedelta
from urllib.request import urlopen

import numpy as np
from astroquery.mast import Observations as obs
from natsort import natsorted
from pandas import DataFrame, read_csv, Categorical, concat

from ..console import progress, say, waiting
from rich import print
from thefuzz import process

from ..utils import cache
from ..utils.paths import DATA_DIR


ARCHIVE_TIMEOUT = 60         # total seconds per refresh when a cached copy exists
ARCHIVE_FIRST_TIMEOUT = 1800 # total seconds when there is no cache to fall back on
ARCHIVE_MAX_AGE = 7    # days before a cached archive is refreshed

_NASA_TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+'

NASA_URL = (
    _NASA_TAP +
    'pl_name,tic_id,pl_orbper,pl_orbsmax,pl_radj,pl_bmasse,pl_bmassj,pl_orbeccen,ttv_flag,'
    'st_teff,st_rad,st_mass,st_met,st_logg,pl_tranmid,pl_trandur,'
    'st_tefferr1,st_raderr1,st_raderr2,st_masserr1,st_masserr2,st_meterr1,st_loggerr1,'
    'pl_orbincl,pl_orblper,ra,dec,sy_pmra,sy_pmdec,glat,glon,sy_dist,sy_plx,sy_tmag,'
    'pl_orbpererr1,pl_tranmiderr1,pl_orbsmaxerr1,pl_radjerr1,pl_orbinclerr1,'
    'pl_orblpererr1,pl_orbeccenerr1,pl_orbeccenerr2,pl_orbeccenlim,pl_bmassjerr2,pl_bmassprov'
    '+from+pscomppars&format=csv')
NASA_FULL_URL = _NASA_TAP + '*+from+ps&format=csv'
EU_URL = 'http://exoplanet.eu/catalog/csv'
OEC_URL = ('https://raw.githubusercontent.com/OpenExoplanetCatalogue/'
           'oec_tables/master/comma_separated/open_exoplanet_catalogue.txt')
ORG_URL = 'http://exoplanets.org/csv-files/exoplanets.csv'
EXOCLOCK_URL = 'https://www.exoclock.space/database/planets_json'
K2_URL = _NASA_TAP + '*+from+k2pandc&format=csv'
ORG_FROZEN = ("exoplanets.org has not been updated since 20 June 2019, so its values are out of date. "
              "It is only used because archive='org' or 'all' was requested.")

# Column names every loaded archive is mapped to
EU_COLUMNS = ['pl_name', 'pl_radj', 'pl_orbper', 'pl_orbsmax',
              'pl_orbeccen', 'pl_orbeccenerr2', 'pl_orbincl', 'pl_orblper', 'pl_tranmid', 'st_met',
              'st_meterr1', 'st_mass', 'st_rad',
              'st_raderr1', 'st_teff', 'st_tefferr1']
OEC_COLUMNS = ['pl_name', 'pl_radj', 'pl_orbper', 'pl_orbsmax',
               'pl_orbeccen', 'pl_orblper', 'pl_orbincl', 'st_mass',
               'st_rad', 'st_met', 'st_teff']
ORG_COLUMNS = ['pl_orbeccen', 'st_met', 'st_meterr1', 'pl_orbincl',
               'st_logg', 'st_loggerr1', 'st_mass', 'pl_name',
               'pl_orbper', 'pl_radj', 'st_rad', 'st_raderr1', 'pl_orbsmax',
               'st_teff', 'st_tefferr1', 'pl_tranmid']

# Each archive's own column names, mapped to the common ones. A file is read by these names (pandas returns the columns in
# the file's order, not in the order asked for, so renaming by position scrambled a table if an archive reordered its columns).
EU_MAP = {'radius': 'pl_radj', 'orbital_period': 'pl_orbper', 'semi_major_axis': 'pl_orbsmax', 'eccentricity': 'pl_orbeccen',
          'eccentricity_error_min': 'pl_orbeccenerr2', 'inclination': 'pl_orbincl', 'omega': 'pl_orblper',
          'tzero_tr': 'pl_tranmid', 'star_metallicity': 'st_met', 'star_metallicity_error_max': 'st_meterr1',
          'star_mass': 'st_mass', 'star_radius': 'st_rad', 'star_radius_error_max': 'st_raderr1', 'star_teff': 'st_teff',
          'star_teff_error_max': 'st_tefferr1'}
OEC_MAP = {'name': 'pl_name', 'radius': 'pl_radj', 'period': 'pl_orbper', 'semimajoraxis': 'pl_orbsmax',
           'eccentricity': 'pl_orbeccen', 'periastron': 'pl_orblper', 'inclination': 'pl_orbincl',
           'hoststar_mass': 'st_mass', 'hoststar_radius': 'st_rad', 'hoststar_metallicity': 'st_met',
           'hoststar_temperature': 'st_teff'}
ORG_MAP = {'NAME': 'pl_name', 'R': 'pl_radj', 'PER': 'pl_orbper', 'SEP': 'pl_orbsmax', 'ECC': 'pl_orbeccen', 'I': 'pl_orbincl',
           'TT': 'pl_tranmid', 'MSTAR': 'st_mass', 'RSTAR': 'st_rad', 'RSTARUPPER': 'st_raderr1', 'FE': 'st_met',
           'FEUPPER': 'st_meterr1', 'LOGG': 'st_logg', 'LOGGUPPER': 'st_loggerr1', 'TEFF': 'st_teff', 'TEFFUPPER': 'st_tefferr1'}

# What a download must hold to be taken for the archive it was asked for. A short error body or an empty table is parsed
# as a csv without complaint, and would replace a good cache that is then kept for ARCHIVE_MAX_AGE days.
MIN_ROWS = 50
REQUIRED_COLUMNS = {'nasa': ('pl_name', 'pl_orbper', 'pl_tranmid'), 'kep': ('pl_name',), 'eu': ('orbital_period',),
                    'oec': ('name', 'period'), 'org': ('NAME', 'PER')}      # ExoClock's table always has its columns: its rows are checked


def lacks_columns(name, path):
    '''
    Whether the cached table at `path` was saved by a version of Firefly that asked NASA for fewer columns than this one, or cannot be read. A check that needs a
    column which is not there says nothing (ADR 0079's was silent for a week after an upgrade). Only NASA's is asked for by its columns: False for the others.
    '''
    if name != 'nasa':
        return False
    try:
        there = read_csv(path, nrows=0).columns
    except Exception:
        return True
    wanted = NASA_URL.split('query=select+')[1].split('+from+')[0].split(',')
    return not set(wanted) <= set(there)


def check_table(name, table):
    '''
    Raise ValueError unless `table` (a download for the archive `name`) has at least MIN_ROWS rows and the columns
    Firefly reads from that archive (REQUIRED_COLUMNS; exoplanet.eu names its first column 'name' or '# name').
    '''
    missing = [c for c in REQUIRED_COLUMNS.get(name, ()) if c not in table.columns]
    if name == 'eu' and not ({'name', '# name'} & set(table.columns)):
        missing.append('name')
    if missing or len(table) < MIN_ROWS:
        raise ValueError(f'the {name.upper()} download is not the archive: {len(table)} rows, missing columns {missing}, '
                         f'columns {list(table.columns)[:4]}')


def _read_by_name(path, mapping, columns):
    '''The csv at `path` with the columns of `mapping` (archive name to common name), renamed and in the order `columns`.'''
    return read_csv(path, usecols=list(mapping)).rename(columns=mapping)[columns]


def _fetch_csv(url, timeout=ARCHIVE_TIMEOUT, sock_timeout=15):
    '''
    Download a csv with a hard overall deadline. A socket timeout only
    covers gaps between bytes, so a slow trickle (exoplanet.eu) is
    cut off by checking the elapsed time while streaming.

    Parameters
    ----------
    url : str
        Address of the csv.
    timeout : float, optional
        Total seconds allowed for the whole download. The default is
        ARCHIVE_TIMEOUT.
    sock_timeout : float, optional
        Seconds allowed for each socket operation. The default is 15.

    Returns
    -------
    DataFrame
        The parsed csv.

    Raises
    ------
    TimeoutError
        If the download takes longer than `timeout` seconds in total.
    Network errors from urlopen (URLError, socket.timeout) are not caught.
    '''
    return read_csv(io.BytesIO(_download(url, timeout, sock_timeout)))


def _download(url, timeout, sock_timeout):
    '''The bytes at `url`, with the hard overall deadline described in _fetch_csv.'''
    start = time.monotonic()
    chunks = []
    # urlopen's timeout is per socket operation, so also enforce a deadline.
    # urllib (like pandas) uses the system certificate store.
    with urlopen(url, timeout=sock_timeout) as r:
        while True:
            chunk = r.read(65536)
            if not chunk:
                break
            chunks.append(chunk)
            if time.monotonic() - start > timeout:
                raise TimeoutError(f'Download exceeded {timeout}s')
    return b''.join(chunks)


def planet_key(name):
    '''A planet name reduced to lower-case letters, digits and dots: ExoClock writes TrES-2b where NASA writes TrES-2 b.'''
    return re.sub(r'[^a-z0-9.]', '', str(name).lower())


EXOCLOCK_COLUMNS = ['pl_name', 'key', 't0', 't0_err', 'P', 'P_err', 'ref']


def _fetch_exoclock(url, timeout=ARCHIVE_TIMEOUT, sock_timeout=15):
    '''
    ExoClock's planet table (its `planets_json`) as a DataFrame with the columns EXOCLOCK_COLUMNS:
    the name, the name's key, the ephemeris (mid-time and period in BJD_TDB and days, with their
    errors) and the reference of that ephemeris ('OSF.IO' is the ExoClock IV catalogue). Planets
    without a positive period or an error are left out (ADR 0025).
    '''
    return exoclock_frame(json.loads(_download(url, timeout, sock_timeout)))


def exoclock_frame(planets):
    '''The EXOCLOCK_COLUMNS table of the parsed json `planets` (a dict of planet entries).'''
    rows = []
    for v in planets.values():
        try:
            t0, P = float(v['ephem_mid_time']), float(v['ephem_period'])
            e_t0, e_P = abs(float(v['ephem_mid_time_e1'])), abs(float(v['ephem_period_e1']))
        except (KeyError, TypeError, ValueError):
            continue
        if P > 0 and t0 > 0 and e_P > 0 and e_t0 > 0:
            rows.append([v['name'], planet_key(v['name']), t0, e_t0, P, e_P, v.get('ephem_parameters_ref', '')])
    return DataFrame(rows, columns=EXOCLOCK_COLUMNS)



def archive_summary(outcomes):
    '''
    One line for the outcomes of refresh_one, {name: (status, error)}, or '' when every
    cache was current. Archives are listed in name order so the line does not depend on
    which download finished first.
    '''
    if all(status == 'current' for status, _ in outcomes.values()):
        return ''
    parts = []
    for status, label in ('downloaded', 'downloaded'), ('updated', 'updated'):
        names = sorted(n.upper() for n, (st, _) in outcomes.items() if st == status)
        if names:
            parts.append(f"{', '.join(names)} {label}")
    for status, label in (('stale', 'update failed, using the old copy'),
                          ('missing', 'unavailable, continuing without it')):
        found = sorted((n.upper(), e) for n, (st, e) in outcomes.items() if st == status)
        if found:
            parts.append('; '.join(f'{n} {label} ({e})' for n, e in found))
    current = sorted(n.upper() for n, (st, _) in outcomes.items() if st == 'current')
    if current:
        parts.append(f"{', '.join(current)} current")
    return 'Archives: ' + '; '.join(parts) + '.'



def with_columns_of(df, blank):
    '''
    `df` with every column of the empty frame `blank` added (empty, after its own columns) and a fresh index.
    Same table as concat([df, blank], ignore_index=True), which pandas 2.1 and later warn about (FutureWarning:
    concatenation with empty or all-NA entries) and will treat differently.
    '''
    extra = [c for c in blank.columns if c not in df.columns]
    out = df.reset_index(drop=True).reindex(columns=list(df.columns) + extra)
    # concat gave the columns of `blank` its dtype (object): keep that, so the values stay plain Python numbers
    # (np.float64(4.055259) otherwise appears in the printed priors)
    return out.astype({c: blank[c].dtype for c in blank.columns})


class ArchiveCatalog:
    '''
    The exoplanet archives, cached under ./firefly_runs/data and held as data frames
    with a common column structure once load() has run.
    '''

    def __init__(self):
        '''Start with nothing loaded; load() fills the frames.'''
        self.nasa = None
        self.eu = None
        self.oec = None
        self.org = None
        self.exoclock = None
        self._org_ready = False
        self.spearnet = None
        self.spearnet_uncoupled = None

    # ---- downloading ------------------------------------------------------
    def refresh_one(self, download_link, name):
        '''
        Cache an archive to firefly_runs/data/{name}.csv.gz, refreshing it when it is
        missing, older than ARCHIVE_MAX_AGE days or without a column that is needed (`lacks_columns`). If a download fails or times
        out, an existing (stale) cached copy is kept and used. Download errors
        are caught, not raised, and nothing is printed: refresh() reports them all at once.

        `download_link` is the url of the csv and `name` the archive name used
        for the cache file. Returns (status, error): status is 'current' (the cache is
        young enough), 'updated' (a stale copy was replaced), 'downloaded' (there was
        none), 'stale' (the update failed, the old copy stays) or 'missing' (the
        download failed and there is no copy); error is the name of the exception.
        '''
        os.makedirs('firefly_runs/data', exist_ok=True)
        csv = f'firefly_runs/data/{name}.csv.gz'
        shared = cache.shared_dir() and os.path.join(cache.shared_dir(), f'{name}.csv.gz')

        def current(path):
            age = datetime.now() - datetime.fromtimestamp(os.path.getmtime(path))
            return age <= timedelta(days=ARCHIVE_MAX_AGE) and not lacks_columns(name, path)

        cached = os.path.exists(csv)
        if cached and current(csv):
            return 'current', ''
        if shared and os.path.exists(shared):           # another folder may have it (ADR 0094)
            if current(shared) and cache.copy(shared, csv):
                return 'current', ''
            cached = cached or cache.copy(shared, csv)  # an old copy is better than none if the download fails
        try:
            with waiting(f'Downloading the {name.upper()} archive'):
                fetch = _fetch_exoclock if name == 'exoclock' else _fetch_csv
                if cached:
                    # A stale copy is a cheap fallback, so give up quickly.
                    df = fetch(download_link, ARCHIVE_TIMEOUT, 15)
                else:
                    # Nothing to fall back on: be patient (exoplanet.eu is very slow).
                    df = fetch(download_link, ARCHIVE_FIRST_TIMEOUT, 120)
            check_table(name, df)
            tmp = f'{csv}.tmp'
            df.to_csv(tmp, index=False, compression='gzip')
            os.replace(tmp, csv)
            if shared:
                cache.copy(csv, shared)
            return ('updated' if cached else 'downloaded'), ''
        except Exception as e:
            return ('stale' if cached else 'missing'), type(e).__name__

    @staticmethod
    def sources():
        '''
        (name, url) of every archive that is refreshed. exoplanets.org is not: its file was last
        changed on 20 June 2019, so it is downloaded only when archive='org' or 'all' asks for it
        (`ensure_org`, ADR 0024).
        '''
        return [('nasa', NASA_URL), ('kep', K2_URL), ('eu', EU_URL), ('oec', OEC_URL),
                ('exoclock', EXOCLOCK_URL)]

    def ensure_org(self):
        '''
        Download exoplanets.org (once per session) because archive='org' or 'all' asked for it, say
        that its file is frozen in 2019, and load it. Does nothing if it was done already.
        '''
        if self._org_ready:
            return
        self._org_ready = True
        os.makedirs('firefly_runs/data', exist_ok=True)
        status, error = self.refresh_one(ORG_URL, 'org')
        say(ORG_FROZEN + (f' It could not be downloaded again ({error}), so the saved copy is used.' if error else ''))
        if self.nasa is not None:
            blank = DataFrame(columns=self.nasa.columns.tolist())
            self.org = self._tag(self._read_org('firefly_runs/data/org.csv.gz'), blank, 'ORG')

    def refresh(self):
        '''
        Refresh every archive, one thread each, and say once what happened: nothing is
        printed when every cache is current.
        '''
        outcomes = {}

        def work(link, name):
            outcomes[name] = self.refresh_one(link, name)
        threads = [threading.Thread(target=work, args=(link, name), daemon=True)
                   for name, link in self.sources()]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        line = archive_summary({n: o for n, o in outcomes.items() if o})
        if line:
            say(line)

    # ---- loading ----------------------------------------------------------
    def load(self):
        '''
        Refresh the caches and convert all archives to have the same column
        structure.
        '''
        self.refresh()
        self.nasa = read_csv('firefly_runs/data/nasa.csv.gz')
        cols = self.nasa.columns.tolist()
        blank = DataFrame(columns=cols)
        self.spearnet = self._load_spearnet('spear.csv', 'coupled', cols, blank)
        self.spearnet_uncoupled = self._load_spearnet(
            'spear_uncoupled.csv', 'uncoupled', cols, blank)
        self.eu = self._tag(self._read_eu('firefly_runs/data/eu.csv.gz'), blank, 'EU')
        self.nasa['archive'] = 'NASA'
        self.oec = self._tag(self._read_oec('firefly_runs/data/oec.csv.gz'), blank, 'OEC')
        self.org = self._tag(self._read_org('firefly_runs/data/org.csv.gz'), blank, 'ORG')
        self.exoclock = self._read_exoclock('firefly_runs/data/exoclock.csv.gz')

    @staticmethod
    def _read_exoclock(path):
        '''
        The cached ExoClock table, EXOCLOCK_COLUMNS (empty if it is unavailable: NASA's ephemeris is then used, ADR 0025).
        '''
        try:
            return read_csv(path, usecols=EXOCLOCK_COLUMNS)
        except (FileNotFoundError, ValueError):
            return DataFrame(columns=EXOCLOCK_COLUMNS)

    def exoclock_row(self, planet):
        '''ExoClock's entry for `planet` (a dict with t0, t0_err, P, P_err and ref), or None if it has none.'''
        if self.exoclock is None or not len(self.exoclock):
            return None
        hit = self.exoclock[self.exoclock['key'] == planet_key(planet)]
        return None if hit.empty else hit.iloc[0].to_dict()

    @staticmethod
    def _tag(df, blank, archive):
        '''
        Give frame `df` the common columns (from `blank`) and an `archive`
        label, the string `archive`.
        '''
        df = with_columns_of(df, blank)
        df['archive'] = archive
        return df

    @staticmethod
    def _load_spearnet(filename, kind, cols, blank):
        '''
        A bundled SPEARNET results table, empty if the file is missing.
        `filename` is the file under DATA_DIR, `kind` is "coupled" or
        "uncoupled" limb darkening, `cols` the column names used for the empty
        table and `blank` an empty frame with the common columns.
        '''
        path = f'{DATA_DIR}/{filename}'
        label = f'SPEARNET {kind.upper()}'
        try:
            df = with_columns_of(read_csv(path), blank)
        except FileNotFoundError:
            print(f"SPEARNET {kind} file not found: {path}")
            df = DataFrame(columns=cols + ['archive'])
        df['archive'] = label
        return df

    @staticmethod
    def _read_eu(path):
        '''
        The cached exoplanet.eu table under the common column names. Empty if
        it is unavailable or its columns are not recognised.

        `path` is the cached csv.gz. Returns a DataFrame with the columns
        EU_COLUMNS (empty if nothing could be read).
        '''
        try:
            for first in ('# name', 'name'):          # the first column has had both names
                try:
                    return _read_by_name(path, {first: 'pl_name', **EU_MAP}, EU_COLUMNS)
                except ValueError:
                    continue
            full = read_csv(path)                     # the columns are not the ones expected
            print(f"EU CSV columns: {list(full.columns)}")
            return DataFrame(columns=EU_COLUMNS)
        except FileNotFoundError:
            return DataFrame(columns=EU_COLUMNS)      # refresh() has already said it is unavailable

    @staticmethod
    def _read_oec(path):
        '''
        The cached Open Exoplanet Catalogue under the common column names.

        `path` is the cached csv.gz. Returns a DataFrame with the columns
        OEC_COLUMNS (empty if nothing could be read).
        '''
        try:
            df = _read_by_name(path, OEC_MAP, OEC_COLUMNS)
        except FileNotFoundError:
            pass          # refresh() has already said it is unavailable
            df = DataFrame(columns=OEC_COLUMNS)
        except ValueError:
            full = read_csv(path)
            print(f"OEC CSV columns: {list(full.columns)}")
            df = DataFrame(columns=OEC_COLUMNS)
        return df

    @staticmethod
    def _read_org(path):
        '''
        The cached exoplanets.org table under the common column names.

        `path` is the cached csv.gz. Returns a DataFrame with the columns
        ORG_COLUMNS (empty if nothing could be read).
        '''
        try:
            df = _read_by_name(path, ORG_MAP, ORG_COLUMNS)
        except FileNotFoundError:
            pass          # refresh() has already said it is unavailable
            df = DataFrame(columns=ORG_COLUMNS)
        except ValueError:
            full = read_csv(path)
            print(f"ORG CSV columns: {list(full.columns)}")
            df = DataFrame(columns=ORG_COLUMNS)
        return df

    # ---- lookups ----------------------------------------------------------
    @staticmethod
    def _closest(name, names):
        '''
        Fuzzy match `name` against the list `names`: returns (best (name,
        score), ranked matches).
        '''
        names = natsorted(names)
        ratios = process.extract(name, names)
        highest = process.extractOne(name, names)
        return highest, ratios

    def search(self, exoplanet):
        '''
        Fuzzy match `exoplanet` (a planet name) against NASA planets that have
        a TIC ID. The NASA archive must be loaded. Returns (best match, ranked
        matches), where the best match is a (name, score) pair and the ranked
        matches are the top (name, score) pairs, scores 0 to 100.
        '''
        rows = self.nasa[['pl_name', 'tic_id']] \
               .dropna() \
               .drop(['tic_id'], axis=1) .values .tolist()
        return self._closest(exoplanet, [j for i in rows for j in i])

    def search_all(self, exoplanet):
        '''
        Fuzzy match `exoplanet` (a planet name) against the planets of the NASA,
        EU, OEC and ORG archives, which must be loaded. Returns (best match,
        ranked matches) as for search.
        '''
        rows = concat([self.nasa, self.eu, self.oec, self.org])[['pl_name']] \
               .dropna() .drop_duplicates('pl_name') \
               .values .tolist()
        return self._closest(exoplanet, [j for i in rows for j in i])

    def tic(self, exoplanet):
        '''
        TIC ID of a planet, loading the archives first if needed.

        `exoplanet` is the exact NASA planet name. Returns the TIC ID as a
        string as the archive gives it (e.g. 'TIC 12345'). Raises KeyError if
        the name is not among the NASA planets that have a TIC ID.
        '''
        if self.nasa is None:
            self.load()
        df = self.nasa[['pl_name', 'tic_id']] \
            .sort_values('pl_name') \
            .drop_duplicates('pl_name', keep='last')
        tic_df = df .dropna() .set_index('pl_name')
        target = tic_df.loc[[exoplanet]]
        return target['tic_id'] .values .tolist()[0]

    def planet_name(self, tic_id):
        '''
        Planet name for an integer TIC ID, or '' if there is none.

        `tic_id` is the number without the 'TIC ' prefix. The NASA archive
        must be loaded. Returns the planet name as a str.
        '''
        df = self.nasa[['pl_name', 'tic_id']].dropna() \
            .sort_values('pl_name')
        df['tic_id'] = df['tic_id'].str[3:]
        df['tic_id'] = df['tic_id'].astype(int)
        df = df.set_index('tic_id')
        try:
            target = df.loc[[tic_id]]
        except KeyError:
            target = ''
        try:
            return target['pl_name'] .values .tolist()[0]
        except Exception:
            return ''

    # ---- TESS target lists ------------------------------------------------
    def tess_candidate(self):
        '''
        Finds all candidate tic_ids and groups by amount of sector observations.
        '''
        self.load()
        mast = read_csv(f'{DATA_DIR}/Search/TESS_lc.csv.xz')
        for count in range(13, 21):
            df = mast.sort_values('links').reset_index()
            df = df.groupby(df.links.str[-30:-15].astype(int)).size().reset_index(name='Products')
            df = df.loc[df['Products'] == count]
            df = df.rename(columns={'links': 'TIC ID'})
            df['Exoplanet'] = df.apply(lambda row: self.planet_name(row['TIC ID']), axis=1)
            os.makedirs(f'{DATA_DIR}/Candidates', exist_ok=True)
            df.to_csv(f'{DATA_DIR}/Candidates/{count}_sector_candidates.csv', index=False)

    def generate_tess(self, archive='nasa', cadence=120):
        '''
        Counts the SPOC TESS products on MAST for every planet in the archive
        and writes the table, with an estimated number of transits, to
        ML_nasa_tess_viable.csv.xz under DATA_DIR/Targets and firefly_runs/data.

        Parameters
        ----------
        archive : str, optional
            'nasa' or 'nasa_full'. The default is 'nasa'.
        cadence : int, optional
            Exposure time in seconds of the SPOC products to count. The
            default is 120.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            If `archive` is not 'nasa' or 'nasa_full'.
        '''

        def count_products(tic_id):
            '''Counts the amount of TESS fitsfiles on MAST.'''
            time.sleep(0.01)
            search = obs.query_criteria(dataproduct_type=['timeseries'],
                                        project='TESS',
                                        provenance_name=['SPOC'],
                                        t_exptime=cadence,
                                        target_name=tic_id).to_pandas()
            search = search[search['t_exptime'] == cadence]
            search = search[~search.dataURL.str.endswith('_dvt.fits')]
            return len(search)

        if archive not in ('nasa', 'nasa_full'):
            raise ValueError("Only the 'nasa' and 'nasa_full' archives have the TIC "
                             f"IDs this needs, not {archive!r}.")
        self.load()
        if archive == 'nasa':
            df = self.nasa
        else:
            print('Downloading the full NASA archive.')
            df = read_csv(NASA_FULL_URL)
            print('Download complete.')
        print('Generating product list and transit counts.')
        print('MAST is searched once for each planet, which can take a long time.')
        df['tic_id'] = df['tic_id'].str.replace('TIC ', '')
        counted = []
        with progress('Counting the TESS light curves on MAST') as tick:
            def count_one(tic_id):
                counted.append(1)
                tick(f'{len(counted)} of {len(df)} planets')
                return count_products(tic_id)
            df[f'Products ({cadence} Cadence)'] = df['tic_id'].apply(count_one)
        df['Transits'] = np.ceil((0.8 * 27.4 / df['pl_orbper']) * df[f'Products ({cadence} Cadence)'])
        df['Transits'] = df['Transits'].fillna(-1).astype(int)
        df['pl_name'] = \
            Categorical(df['pl_name'],
                        ordered=True,
                        categories=natsorted(df['pl_name'].unique()))
        df = df.sort_values('pl_name')
        df.to_csv(f'{DATA_DIR}/Targets/ML_nasa_tess_viable.csv.xz', index=False)
        df.to_csv('firefly_runs/data/ML_nasa_tess_viable.csv.xz', index=False)
        print('Operation completed.')


catalog = ArchiveCatalog()

# ---- target lists -------------------------------------------------------------


def tess_candidate():
    '''
    Find all candidates observed by TESS, grouped by the number of sectors.

    The results are saved to the Candidates folder within the package data.
    '''
    catalog.tess_candidate()


def gen_tess(archive='nasa', cadence=120):
    '''
    Create a list of planets with TESS lightcurves.

    The SPOC lightcurves on MAST are counted for every planet in the archive, along with an
    estimate of the number of transits. As MAST is searched once for each planet, this can take
    a long time. The list is saved as ML_nasa_tess_viable.csv.xz, both in firefly_runs/data and
    within the package.

    Parameters
    ----------
    archive : str, optional
        Either 'nasa' or 'nasa_full'. The default is 'nasa'.
    cadence : int, optional
        The exposure time of the lightcurves in seconds. The default is 120.

    Raises
    ------
    ValueError
        If archive is not 'nasa' or 'nasa_full'.
    '''
    catalog.generate_tess(archive, cadence)


def tess(archive='eu', survey=None):
    '''
    Return the list of planets with TESS lightcurves which is included with Firefly.

        >>> from firefly import tess
        >>> planets, _, _ = tess('nasa')

    Parameters
    ----------
    archive : str, optional
        The archive which the list was created from. The default is 'eu'.
    survey : str, optional
        If given, keep only the names which contain this text, for example 'WASP'. The default
        is None.

    Returns
    -------
    tuple
        Three lists of names. The first contains the planets in the archive, the second contains
        the same planets sorted by name, and the third contains the planets suitable for finding
        transit timing variations. The first is a pandas Series, unless survey is given.
    '''
    targets = read_csv(f'{DATA_DIR}/Targets/{archive}_tess_viable.csv')['Exoplanet']
    ttv_targets = read_csv(f'{DATA_DIR}/Targets/tess_ttv_viable.csv')['Exoplanet']
    if survey != None:
        targets = [s for s in targets if survey in s]
        ttv_targets = [s for s in ttv_targets if survey in s]
    all_targets = natsorted(targets)
    ttv_targets = natsorted(ttv_targets)
    return targets, all_targets, ttv_targets
