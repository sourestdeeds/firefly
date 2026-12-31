"""
TESS light curves from MAST.
"""
import io
import os
import sys
import time
from shutil import rmtree

import requests
from astropy.config import set_temp_cache
from astropy.table import Table
from astroquery.mast import Observations as obs
from natsort import natsorted
from pandas import DataFrame, read_csv, Categorical, concat
from rich import print
from tabulate import tabulate

from ..prior import archive
from ..config import TESS_LIMIT
from ..console import progress, quiet_progress_bars, quality_mask_line, say, sector_of, tess_found_line, waiting
from ..utils.paths import DATA_DIR
from .base import Mission

FILTER_PATH = 'firefly_runs/data/TESS_filter_path.csv'

# QUALITY values that are dropped
ATTITUDE_TWEAK = 1
SAFE_MODE = 2
COARSE_POINT = 4
EARTH_POINT = 8
ARGABRIGHTENING = 16
DESAT = 32
MANUAL_EXCLUDE = 128
IMPULSIVE_OUTLIER = 512
# The second stray light flag is set automatically by Ames/SPOC based on
# background level thresholds.
STRAYLIGHT2 = 4096
BAD_CALIBRATION_EXCLUDE = 16384

DEFAULT_BITMASK = [ATTITUDE_TWEAK, SAFE_MODE, COARSE_POINT, EARTH_POINT, DESAT,
                   MANUAL_EXCLUDE, IMPULSIVE_OUTLIER, ARGABRIGHTENING,
                   BAD_CALIBRATION_EXCLUDE]
BITMASKS = {'default': DEFAULT_BITMASK, 'hard': DEFAULT_BITMASK + [STRAYLIGHT2]}


def write_filter_path():
    '''Write the filter file that points TransitFit at the TESS transmission curve.'''
    os.makedirs('firefly_runs/data', exist_ok=True)
    try:
        os.remove(FILTER_PATH)
    except FileNotFoundError:
        pass
    df = DataFrame(columns=['filter_idx', 'low_wl', 'high_wl'])
    row = DataFrame([{'filter_idx': 0, 'low_wl': f'{DATA_DIR}/Filters/TESS_filter.csv'}])
    df = concat([df, row], ignore_index=True)
    df.to_csv(FILTER_PATH, index=False, header=True)


class TessMission(Mission):

    '''TESS light curves from MAST, quality-masked, all under one filter.'''
    name = 'tess'
    alone_as_before = True
    label = 'TESS'
    attempts = 5

    def __init__(self, exoplanet, exo_folder, cache=False, hlsp=None,
                 cadence=120, bitmask='default', tic_id=None):
        '''
        hlsp and cadence (seconds) select the MAST products; cache lets astropy
        cache the downloaded FITS files; bitmask is "default", "hard" or
        anything else for none. tic_id (digits only, no 'TIC ' prefix) overrides
        the lookup by planet name.
        '''
        super().__init__(exoplanet, exo_folder)
        self.cache = cache
        self.hlsp = ['SPOC'] if hlsp is None else hlsp
        self.cadence = cadence
        self.bitmask = bitmask
        self.tic_id = tic_id
        self.masked = []          # (label, cadences with a flux that were removed, cadences without one, cadences) per file, for the summary line

    @staticmethod
    def trend_limit(half_length, level, order):
        '''TESS_LIMIT as a fraction of the star's median flux `level` (e-/s), never over 1: the rule ADR 0055 tested for TESS alone (ADR 0062). The length of the curves is not used.'''
        return min(1., TESS_LIMIT / level)

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''
        Take the search settings from the run settings. `exoplanet` and
        `exo_folder` are as for Mission; `config` is the FitConfig, whose
        cache, hlsp, cadence and bitmask are used.
        '''
        return cls(exoplanet, exo_folder, cache=config.cache, hlsp=config.hlsp,
                   cadence=config.cadence, bitmask=config.bitmask)

    def density_cadence(self, files):
        '''
        Returns the requested cadence in seconds (an int, as given to the
        search), not one measured from the `files` of fitted curves.
        '''
        return self.cadence

    def fetch(self, filters):
        '''
        Register the TESS filter in `filters` (a FilterSet) and yield
        (filter index, csv path) per sector.
        '''
        write_filter_path()
        filter_file = read_csv(FILTER_PATH)['low_wl'][0]
        idx = filters.add(self.label, filter_file, '', self.label, self)
        csvs, _ = self.download()
        for csv in csvs:
            yield idx, csv

    def download(self):
        '''
        Download every matching light curve and write it as a csv with columns
        Time, Flux, Flux err. Returns (csv paths, sector numbers).
        '''
        data = self._search()
        links = data['dataURL'].tolist()
        sectors = natsorted(data['sequence_number'].values.tolist())
        say(tess_found_line(self.exoplanet, self.tic_id, self.cadence,
                            ', '.join(sorted(set(data['provenance_name']))), sectors))
        if len(links) > 1:
            self._print_products(data)
        csvs = []
        os.makedirs('firefly_runs/data/cache', exist_ok=True)
        with progress('Reading the TESS light curves') as tick:
            for j, link in enumerate(links):
                seen = len(self.masked)
                label = sector_of(data['obs_id'][j]) or data['obs_id'][j]
                tick(f'{j + 1} of {len(links)}, {label}: downloading')
                csvs.append(self._save(self._read(link), data['obs_id'][j]))
                done = f'{self.masked[-1][1]} cadences masked' if len(self.masked) > seen else 'saved'
                tick(f'{j + 1} of {len(links)}, {label}: {done}')
        if self.masked:
            say(quality_mask_line(self.masked, self.bitmask))
        csvs = natsorted(csvs)
        print('\nSplitting up the lightcurves into separate epochs:')
        return csvs, sectors

    def _search(self):
        '''
        Query MAST and return the light curve products at the chosen cadence.
        Exits, removing the run folder, if there are none.
        '''
        if self.tic_id is None:
            self.tic_id = archive.catalog.tic(self.exoplanet).replace('TIC ', '')
        search = self._query().to_pandas()
        if len(search) == 0:
            self._nothing_found()
        data = search[['obs_id', 'target_name', 'dataURL', 't_exptime',
                       'provenance_name', 'project', 'sequence_number']].copy()   # a copy: columns are set below
        data['dataURL'] = ['https://mast.stsci.edu/api/v0.1/Download/file/?uri=' +
                           data['dataURL'][i] for i in range(len(search))]
        data = data[data['t_exptime'] == self.cadence]
        data = data[~data.dataURL.str.endswith('_dvt.fits')].reset_index(drop=True)
        if len(data) == 0:              # rows, but no light curve among them (data validation files only)
            self._nothing_found()
        return data

    def _nothing_found(self):
        '''Stop the run, removing its folder, because MAST has no light curve of the planet at this cadence.'''
        rmtree(self.exo_folder)
        print(f'Search result contains no data products for {self.exoplanet}.')
        sys.exit(f'Search result contains no data products for {self.exoplanet}.')

    def _query(self):
        '''
        The MAST query for this target, retried `attempts` times because the
        server sometimes answers with a transient error.

        Raises
        ------
        Exception
            The last error from MAST if every attempt fails.
        '''
        for attempt in range(self.attempts):
            try:
                with waiting('Asking MAST for the TESS light curves'):
                    return obs.query_criteria(dataproduct_type=['timeseries'],
                                              project='TESS',
                                              provenance_name=self.hlsp,
                                              t_exptime=self.cadence,
                                              target_name=self.tic_id)
            except Exception as e:
                if attempt == self.attempts - 1:
                    raise
                print(f'MAST query attempt {attempt + 1}/{self.attempts} '
                      f'failed: {e}')
                time.sleep(5 * (attempt + 1))

    @staticmethod
    def _print_products(data):
        '''
        Print the table of products found. `data` is the DataFrame of products
        from _search. Returns nothing.
        '''
        show = data[['obs_id', 'target_name', 't_exptime',
                     'provenance_name', 'project']]
        show = show.rename(columns={"obs_id": "Product",
                                    "target_name": "TIC ID",
                                    "t_exptime": "Cadence",
                                    "provenance_name": "HLSP",
                                    "project": "Mission"})
        show['Product'] = \
            Categorical(show['Product'],
                        ordered=True,
                        categories=natsorted(show['Product'].unique()))
        show = show.sort_values('Product')
        say(tabulate(show, tablefmt='psql', showindex=False, headers='keys'))

    def _read(self, link):
        '''
        The FITS table behind a link, with bounded retries.

        Raises
        ------
        RuntimeError
            If every one of `attempts` downloads fails.
        '''
        last_error = None
        for attempt in range(self.attempts):
            try:
                with set_temp_cache('firefly_runs/data/cache'), quiet_progress_bars():
                    return Table.read(link, cache=self.cache)
            except Exception as e:
                last_error = e
            try:
                # astropy verifies TLS against certifi only; requests also
                # honours REQUESTS_CA_BUNDLE / the system store (proxies).
                r = requests.get(link, timeout=(10, 300))
                r.raise_for_status()
                return Table.read(io.BytesIO(r.content), format='fits')
            except Exception as e:
                last_error = e
            print(f'Download attempt {attempt + 1}/{self.attempts} failed for {link}: '
                  f'{last_error}')
            time.sleep(5 * (attempt + 1))
        raise RuntimeError(f'Could not download {link}: {last_error}')

    def _save(self, table, mast_name):
        '''
        Keep the FITS `table` and write the quality-masked csv, named after
        `mast_name`. Returns the absolute csv path.
        '''
        folder = f'{self.exo_folder}/mastDownload/{mast_name}'
        os.makedirs(folder, exist_ok=True)
        table.write(f'{folder}/{mast_name}.fits', overwrite=True)
        df = table.to_pandas()
        df['TIME'] = df['TIME'] + 2457000
        df = df[['TIME', 'PDCSAP_FLUX', 'PDCSAP_FLUX_ERR', 'QUALITY']]
        if self.bitmask in ('default', 'hard'):
            # QUALITY is a bit field (a cadence can carry several flags, 36 = 4 + 32): remove it if any bit is in the mask
            mask = 0
            for flag in BITMASKS[self.bitmask]:
                mask |= int(flag)
            kept = df[(df['QUALITY'].to_numpy().astype(int) & mask) == 0].drop('QUALITY', axis=1)
            empty = df[['TIME', 'PDCSAP_FLUX']].isna().any(axis=1).sum()
            left = kept[['TIME', 'PDCSAP_FLUX']].notna().all(axis=1).sum()
            self.masked.append((sector_of(mast_name) or mast_name, int(len(df) - empty - left), int(empty), len(df)))
        else:
            kept = df.drop('QUALITY', axis=1)
        kept = kept.rename(columns={'TIME': 'Time',
                                    'PDCSAP_FLUX': 'Flux',
                                    'PDCSAP_FLUX_ERR': 'Flux err'})
        csv = f'{folder}/{mast_name}.csv'
        kept.to_csv(csv, index=False, na_rep='nan')
        return f'{os.getcwd()}/{csv}'
