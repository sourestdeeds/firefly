"""
Finding and reducing WFC3/IR G141 transit visits from MAST (ADR 0012, revised 2026-12-13; used by the HST mission, ADR 0032).

Iraclis (Tsiaras et al.) is a dependency and runs in this process: Firefly writes its parameter file,
calls `iraclis.process_visit`, and reads the white-light curve it extracts. Iraclis fetches its own
calibration files into the user's home the first time it runs (about 530 MB). Until 2026-12-13 Firefly
never imported it and ran it in a separate interpreter with the network closed, a pickle allowlist
and checksummed calibration downloads; that was dropped when Firefly came to run on the owner's own machine.
"""
import contextlib
import csv
import hashlib
import json
import os
import pickle

import numpy as np

from .hst_systematics import orbit_index
from .reduction import Reduction

MJD = 2400000.5
# Visits are named by the first six characters of the exposures' obs_id (iccz30)
VISIT_CHARS = 6
GRISM = 'G141'
# The longest visit chosen automatically (ADR 0032). ADR 0011 validated Eq. 29 on four orbits; five is a margin, not a result
MAX_ORBITS = 5


def visit_name(obs_id):
    '''The visit an exposure belongs to: the first six characters of its obs_id.'''
    return str(obs_id)[:VISIT_CHARS]


def select_visits(table, t0, P, t14):
    '''
    The G141 visits in a MAST table that hold a whole transit.

    `table` has one row per exposure with obs_id, filters, t_min and t_max (MJD, UTC);
    t0 is the ephemeris in BJD days, P in days and t14 in minutes. The first orbit is
    dropped from the fit (ADR 0011), so a visit is kept only if it has a second orbit and
    some transit, plus a margin of half its duration on each side, lies between the start
    of that orbit and the end of the visit. A visit is left out if a secondary eclipse
    (half a period after a transit, a circular orbit assumed) falls in that stretch,
    because Eq. 29 cannot absorb it. The MAST times are UTC and can be minutes from
    BJD_TDB, which is enough to choose a visit and is never used in a fit.

    Composite products (obs_id starting 'hst_') are ignored.

    Returns (kept, left_out): kept is a list of dicts with the visit name, exposures,
    start and end (MJD), the transit centre (MJD) and the orbit count, sorted by start;
    left_out is a list of (visit, reason).
    '''
    half = t14 / 2 / 1440.
    t0 = t0 - MJD
    kept, left_out = [], []
    rows = table[(table['filters'] == GRISM) & ~table['obs_id'].astype(str).str.startswith('hst_')]
    for visit, group in rows.groupby(rows['obs_id'].map(visit_name)):
        group = group.sort_values('t_min')
        starts = group['t_min'].to_numpy()
        orbit = orbit_index(starts)
        if orbit.max() < 1:
            left_out.append((visit, 'fewer than two orbits'))
            continue
        start, end = starts[orbit == 1].min(), group['t_max'].max()
        k = np.arange(np.floor((start - t0) / P) - 1, np.ceil((end - t0) / P) + 2)
        transits = t0 + P * k
        whole = [c for c in transits if start <= c - 2 * half and c + 2 * half <= end]
        eclipse = [c for c in transits + P / 2 if start - half <= c <= end + half]
        if not whole:
            left_out.append((visit, 'no whole transit after the first orbit'))
        elif eclipse:
            left_out.append((visit, 'a secondary eclipse falls in the visit'))
        else:
            kept.append(dict(visit=visit, exposures=len(group), start=float(starts[0]),
                             end=float(end), transit=float(whole[0]),
                             orbits=int(orbit.max()) + 1))
    return sorted(kept, key=lambda v: v['start']), left_out


PARAMETERS = '''data_directory                     {folder}
output_directory_copy              False
reduction                          True
splitting                          False
extraction                         True
splitting_extraction               False
fitting_white                      False
fitting_spectrum                   False
target_x_offset                    0.0
target_y_offset                    0.0
aperture_lower_extend              -20.0
aperture_upper_extend              20.0
extraction_method                  gauss
extraction_gauss_sigma             47.0
method                             claret
white_lower_wavelength             default
white_upper_wavelength             default
white_ldc1                         default
white_ldc2                         default
white_ldc3                         default
white_ldc4                         default
bins_file                          default_high
planet                             auto
star_teff                          auto
star_logg                          auto
star_meta                          auto
rp_over_rs                         auto
fp_over_fs                         auto
period                             auto
sma_over_rs                        auto
eccentricity                       auto
inclination                        auto
periastron                         auto
mid_time                           auto
apply_up_down_stream_correction    False
exclude_initial_orbits             1
exclude_final_orbits               0
exclude_initial_orbit_points       0
mcmc_iterations                    300000
mcmc_walkers                       50
mcmc_burned_iterations             200000
spectral_mcmc_iterations           60000
spectral_mcmc_walkers              50
spectral_mcmc_burned_iterations    10000
first_orbit_ramp                   True
second_order_ramp                  False
mid_orbit_ramps                    True
fit_ldc1                           False
fit_ldc2                           False
fit_ldc3                           False
fit_ldc4                           False
fit_inclination                    False
fit_sma_over_rs                    False
fit_mid_time                       True
'''


def parameters_hash():
    '''A short hash of the Iraclis parameter file (PARAMETERS): a reduction made with other settings is not reused.'''
    return hashlib.sha1(PARAMETERS.encode()).hexdigest()[:10]


def parameters_text(folder):
    '''
    Iraclis' parameter file for the reduction and extraction of the visit in `folder`
    (the settings of the hand-run reduction in ADR 0011; the fitting switches are off,
    because Firefly fits). Iraclis reads each line with split(), so a folder with a space
    in it would be cut short: raises ValueError for one. Returns a str.
    '''
    if len(str(folder).split()) != 1:
        raise ValueError(f'Iraclis cannot read a folder with a space in it: {folder!r}.')
    return PARAMETERS.format(folder=folder)


def choose_files(headers):
    '''
    Which downloaded files Iraclis wants. `headers` maps a file name to the FILTER of its
    header: the grism's spectra as raw files (G141 exposures) and the direct images as
    flt files (the narrow-band filters, F126N here); anything else, including the
    calibrated spectra and the 'hst_' products, is dropped. Returns a sorted list of names.
    '''
    keep = []
    for name, filt in headers.items():
        if name.startswith('hst_'):
            continue
        direct = str(filt).startswith('F')
        if (direct and name.endswith('_flt.fits')) or (str(filt) == GRISM
                                                       and name.endswith('_raw.fits')):
            keep.append(name)
    return sorted(keep)


def find_visits(exoplanet, archive='nasa', visits=None):
    '''
    The WFC3/IR G141 transit visits of a planet on MAST, chosen by `select_visits` under
    the archive ephemeris, or the named `visits` (a list such as ['iccz30']) as they are.
    Prints the choice and what was left out and why.

    Returns (name, kept, proposals): the archive's name for the planet, the list of visit
    dicts (see select_visits) and a dict of visit to MAST proposal id.
    '''
    from astroquery.mast import Observations
    from rich import print

    from ..prior_builder import PriorBuilder
    from .base import host_name, is_target_of

    builder = PriorBuilder(exoplanet, archive=archive)
    builder.match_name()
    builder.build()
    name = builder.exoplanet
    host = host_name(name)
    result = Observations.query_criteria(obs_collection='HST', instrument_name='WFC3/IR',
                                         filters=GRISM, target_name=host + '*')
    table = result['obs_id', 'target_name', 'filters', 't_min', 't_max', 'proposal_id'].to_pandas() if len(result) else None
    if table is not None:               # the wildcard also finds the stars whose number only begins the same
        table = table[table['target_name'].map(lambda target: is_target_of(target, host))].reset_index(drop=True)
    if table is None or not len(table):
        raise ValueError(f'MAST has no WFC3/IR {GRISM} observations of {name}.')
    kept, left_out = select_visits(table, builder.t0, builder.P, builder.t14)
    if visits is None:
        kept, left_out = dedicated(kept, left_out)
    else:
        have = {v['visit']: v for v in kept}
        names = table['obs_id'].map(visit_name)
        missing = [v for v in visits if v not in set(names)]
        if missing:
            raise ValueError(f'MAST has no {GRISM} visit {missing} for {name}.')
        kept = [have[v] if v in have else dict(visit=v, exposures=int((names == v).sum()))
                for v in visits]
    print(f'{name}: {len(kept)} {GRISM} visits: ' + ', '.join(v['visit'] for v in kept))
    for visit, why in left_out:
        print(f'  left out {visit}: {why}')
    proposals = {visit_name(o): str(p) for o, p in zip(table['obs_id'], table['proposal_id'])}
    return name, kept, proposals


def download_visit(workdir, visit, proposal):
    '''
    Download one visit's files from MAST into workdir/visit_<visit>/raw_data, choosing by
    the FILTER in each header (choose_files). Returns the number of files in the folder.
    '''
    import shutil

    from astroquery.mast import Observations
    from astropy.io import fits

    raw = os.path.join(workdir, f'visit_{visit}', 'raw_data')
    os.makedirs(raw, exist_ok=True)
    found = Observations.query_criteria(obs_collection='HST', proposal_id=proposal,
                                        instrument_name='WFC3/IR', obs_id=f'{visit}*')
    products = Observations.get_product_list(found)
    names = [str(n) for n in products['productFilename']]
    wanted = products[[n.endswith(('_flt.fits', '_raw.fits')) for n in names]]
    got = Observations.download_products(wanted, download_dir=os.path.join(workdir, 'mast', visit),
                                         mrp_only=False)
    headers = {os.path.basename(p): fits.getheader(p).get('FILTER', '')
               for p in got['Local Path']}
    paths = {os.path.basename(p): p for p in got['Local Path']}
    for n in choose_files(headers):
        shutil.copy(paths[n], os.path.join(raw, n))
    return len(os.listdir(raw))


def check_download(workdir, visit, exposures):
    '''
    Raise ValueError unless workdir/visit_<visit>/raw_data holds one raw spectrum for each
    of the `exposures` on MAST and at least one direct image, so that an interrupted copy is
    not reduced. Returns the number of files.
    '''
    raw = os.path.join(workdir, f'visit_{visit}', 'raw_data')
    names = os.listdir(raw) if os.path.isdir(raw) else []
    spectra = sum(n.endswith('_raw.fits') for n in names)
    direct = sum(n.endswith('_flt.fits') for n in names)
    if spectra != exposures or direct < 1 or any(n.startswith('hst_') for n in names):
        raise ValueError(f'{raw} holds {spectra} spectra and {direct} direct images, but MAST '
                         f'lists {exposures} exposures; delete the folder to download again.')
    return len(names)


def export_light_curve(folder, out_csv, out_json):
    '''
    Turn the white-light curve that Iraclis extracted for the visit in `folder` into `out_csv` (Time in
    BJD_TDB, Flux, Flux_err, ScanDirection 1 or -1, one row per exposure) and `out_json` (the band in
    angstrom). Reads Iraclis' own pickle, which is Iraclis' output on this machine. Raises ValueError if
    the arrays differ in length.
    '''
    with open(os.path.join(folder, 'results', 'extracted_light_curves.pickle'), 'rb') as f:
        data = pickle.load(f)
    white = data['white']
    time = np.asarray(data['bjd_tdb_array'], float)
    scan = np.asarray(data['spectrum_direction_array']).astype(int)
    flux, error = np.asarray(white['flux'], float), np.asarray(white['error'], float)
    if not (len(time) == len(scan) == len(flux) == len(error)):
        raise ValueError('the extracted arrays differ in length')
    # written under other names and moved into place, the json last: a visit is reduced only when its json is there, so
    # an interruption leaves a visit that is reduced again and not one that is half there for ever
    with open(out_csv + '.part', 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Time', 'Flux', 'Flux_err', 'ScanDirection'])
        for row in zip(time, flux, error, scan):
            writer.writerow([repr(float(row[0])), repr(float(row[1])), repr(float(row[2])), int(row[3])])
    with open(out_json + '.part', 'w') as f:
        json.dump(dict(lower=float(white['lower_wavelength']), upper=float(white['upper_wavelength']),
                       parameters=parameters_hash()), f)
    os.replace(out_csv + '.part', out_csv)
    os.replace(out_json + '.part', out_json)


def run_iraclis(workdir, visit):
    '''
    Reduce one downloaded visit in this process and write workdir/<visit>.csv and <visit>.json
    (export_light_curve). Iraclis runs with `workdir` as the current directory and a relative visit folder
    (its parameter file cannot hold a path with a space); its printed output goes to
    workdir/iraclis_<visit>.log. Raises ValueError if Iraclis is not installed or fails.
    '''
    try:
        import iraclis
    except ImportError as e:
        raise ValueError(f'Iraclis is not installed ({e}); it is a dependency of Firefly: pip install iraclis.') from e
    params = f'params_{visit}.txt'
    folder = f'visit_{visit}'
    with open(os.path.join(workdir, params), 'w') as f:
        f.write(parameters_text(folder))
    log = os.path.join(workdir, f'iraclis_{visit}.log')
    import matplotlib.pyplot as plt
    here = os.getcwd()
    backend = plt.get_backend()
    # pyplot is imported (by Firefly) before this runs, so the MPLBACKEND variable would come too late: switch the live backend, which closes open figures
    plt.switch_backend('Agg')
    try:
        os.chdir(workdir)
        with open(log, 'w') as out, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
            iraclis.process_visit(parameters_file=params)
        export_light_curve(folder, f'{visit}.csv', f'{visit}.json')
    except Exception as e:
        raise ValueError(f'Iraclis failed on {visit} ({type(e).__name__}: {e}); see {log}.') from e
    finally:
        os.chdir(here)
        plt.switch_backend(backend)


def iraclis_version():
    '''The installed Iraclis version (it keys the cache). Raises ImportError, saying how to install it, if there is none.'''
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version('iraclis')
    except PackageNotFoundError:
        raise ImportError('Iraclis is not installed; it is a dependency of Firefly: pip install iraclis.')


def cache_folder(name):
    '''
    Where a planet's downloads and reductions are kept: firefly/data/hst/<planet>/iraclis-<version>, under the working
    directory like the archive tables and outside any run folder, which is zipped and may be deleted (ADR 0032).
    Another Iraclis version gets its own folder, so a reduction is never reused across versions.
    '''
    return IraclisReduction.cache_folder(name)


def dedicated(kept, left_out, limit=MAX_ORBITS):
    '''
    The visits of `select_visits` that are dedicated transit visits: at most `limit` orbits. Eq. 29 was validated on
    four-orbit visits only (ADR 0011); a longer one is a phase curve, which has a slope and variations it has no term for.
    `kept` and `left_out` are what select_visits returned. Returns (kept, left_out) with the long visits moved across,
    each with its reason.
    '''
    short = [v for v in kept if v['orbits'] <= limit]
    long = [(v['visit'], f"{v['orbits']} orbits, not a dedicated transit visit (Eq. 29 was validated on four); "
                         'name it in hst_visits to use it') for v in kept if v['orbits'] > limit]
    return short, left_out + long


def read_visits(folder, visits):
    '''
    The reduced visits in `folder`, in the order of `visits` (names). Returns a list of dicts with the visit, `data` (a
    DataFrame of Time in BJD_TDB, Flux, Flux_err and ScanDirection) and `band`, Iraclis' white-light band in nm as
    (low, high). Raises ValueError if the visits were reduced in different bands.
    '''
    from pandas import read_csv
    out = []
    for visit in visits:
        with open(os.path.join(folder, f'{visit}.json')) as f:
            band = json.load(f)
        out.append(dict(visit=visit, data=read_csv(os.path.join(folder, f'{visit}.csv')),
                        band=(band['lower'] / 10, band['upper'] / 10)))
    bands = {v['band'] for v in out}
    if len(bands) > 1:
        raise ValueError(f'the visits were reduced in different bands (nm): {sorted(bands)}')
    return out


class IraclisReduction(Reduction):
    '''The WFC3/IR G141 transit visits of a planet, reduced with Iraclis (ADR 0012, 0032). The units are visits.'''

    kind = 'hst'
    tool = 'iraclis'

    @classmethod
    def tool_version(cls):
        '''The installed Iraclis version (see iraclis_version).'''
        return iraclis_version()

    def find(self):
        '''The visits on MAST (find_visits); the proposal of each is kept for the download.'''
        name, kept, self.proposals = find_visits(self.exoplanet, archive=self.archive, visits=self.units)
        return name, kept

    def unit_name(self, unit):
        return unit['visit']

    def is_reduced(self, workdir, unit):
        '''
        A visit is reduced when its csv and its json are both there and the json records the Iraclis parameters that are
        in force now (PARAMETERS): the raw data are kept, a reduction made with other settings is done again.
        '''
        visit = unit['visit']
        csv_path, json_path = (os.path.join(workdir, f'{visit}.{ext}') for ext in ('csv', 'json'))
        if not (os.path.exists(csv_path) and os.path.exists(json_path)):
            return False
        try:
            with open(json_path) as f:
                return json.load(f).get('parameters') == parameters_hash()
        except (OSError, ValueError):
            return False

    def empty_message(self, name):
        return f'No {GRISM} visit of {name} holds a whole transit.'

    def fetch(self, workdir, unit):
        '''Download the visit unless its raw folder is filled, then check the number of files (check_download).'''
        from rich import print
        visit = unit['visit']
        raw = os.path.join(workdir, f'visit_{visit}', 'raw_data')
        if not os.path.isdir(raw) or not os.listdir(raw):
            print(f'{visit}: {download_visit(workdir, visit, self.proposals[visit])} files downloaded')
        check_download(workdir, visit, unit['exposures'])

    def reduce(self, workdir, unit):
        '''Reduce the visit in this process (run_iraclis).'''
        from rich import print
        print(f"{unit['visit']}: reducing")
        run_iraclis(workdir, unit['visit'])


def reduce_visits(exoplanet, archive='nasa', visits=None, folder=None):
    '''
    Find, download and reduce a planet's WFC3/IR G141 transit visits, skipping what is already in the cache folder.

    `exoplanet` is matched to the archive as in firefly(), `archive` gives the ephemeris that selects the visits, `visits` (for
    example ['iccz30']) names them instead (any number of orbits), and `folder` is the cache (default `cache_folder`).
    Returns (name, folder, visit names, MAST visit dicts). Raises ValueError if no visit holds a whole transit.
    '''
    return IraclisReduction(exoplanet, archive, visits).run(folder)


def reduce_hst(exoplanet, folder=None, archive='nasa', visits=None):
    '''
    Find, download and reduce a planet's WFC3/IR G141 transit visits without fitting them.

        >>> reduce_hst('wasp43b')

    `firefly('wasp43b', mission='hst')` does this itself, with the same cache, so this is only for reducing ahead of
    time. Iraclis is a dependency and runs in this process. The first time, it fetches its calibration files into your
    home folder (about 530 MB, by its own downloader); each visit is about 200 MB and three take about 20 minutes.

    Parameters
    ----------
    exoplanet : str
        Planet name, matched to the archive as in firefly().
    folder : str
        Where the visits and curves go; default firefly/data/hst/<planet>/iraclis-<version>.
    archive : str
        The archive for the ephemeris that selects the visits.
    visits : list of str
        Use these visits (for example ['iccz30', 'iccz31']) instead of choosing.

    Returns
    -------
    The folder holding <visit>.csv (Time, Flux, Flux_err, ScanDirection) and <visit>.json (the band) for each visit.
    '''
    return reduce_visits(exoplanet, archive=archive, visits=visits, folder=folder)[1]
