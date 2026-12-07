"""
Finding and reducing WFC3/IR G141 transit visits from MAST (ADR 0012).

Firefly never imports Iraclis. The user installs it and gives the interpreter; Firefly
fetches its calibration files over verified TLS and runs it with the network dead.
"""
import hashlib
import json
import os
import io
import pickle
import subprocess
import sys

import numpy as np

from .hst import orbit_index

MJD = 2400000.5
# Visits are named by the first six characters of the exposures' obs_id (iccz30)
VISIT_CHARS = 6
GRISM = 'G141'
# A closed port: nothing listens on the discard port, so any connection that honours a
# proxy variable is refused at once
DEAD_PROXY = 'http://127.0.0.1:9'
PROXY_VARIABLES = ('HTTP_PROXY', 'HTTPS_PROXY', 'ALL_PROXY', 'FTP_PROXY')
# The only globals the calibration pickles use (checked on the files of Iraclis 1.5.4 and
# pylightcurve 4.0.4, 2026-12-07): the manifests use none, the ephemeris tables a numpy array
NUMPY_GLOBALS = frozenset({('numpy.core.multiarray', '_reconstruct'), ('numpy', 'ndarray'),
                           ('numpy', 'dtype'), ('_codecs', 'encode')})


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


class _RestrictedUnpickler(pickle.Unpickler):
    def __init__(self, file, allowed):
        super().__init__(file)
        self.allowed = allowed

    def find_class(self, module, name):
        # every import, call and object construction in a pickle goes through here, whatever
        # the opcode (GLOBAL, STACK_GLOBAL, INST, OBJ, NEWOBJ and the extension opcodes)
        if (module, name) not in self.allowed:
            raise ValueError(f'the pickle needs {module}.{name}, which is not allowed; refused.')
        return super().find_class(module, name)


def load_restricted(data, allowed=frozenset()):
    '''
    Unpickle `data` (bytes) with only the (module, name) globals in `allowed`, none by
    default, which gives plain data. Raises ValueError, before anything is called, if the
    pickle asks for any other global.
    '''
    return _RestrictedUnpickler(io.BytesIO(data), allowed).load()


def contained_environment(home):
    '''
    The environment to run Iraclis in: HOME is `home`, and every connection that honours
    a proxy variable goes to a closed port, so it is refused. This holds only because
    urllib honours the proxy variables and neither Iraclis nor pylightcurve installs an
    opener of its own (ADR 0012); it is not a sandbox. Returns a dict.
    '''
    env = {'PATH': os.environ.get('PATH', os.defpath), 'HOME': str(home),
           'MPLBACKEND': 'Agg', 'NO_PROXY': '', 'no_proxy': ''}
    for name in PROXY_VARIABLES:
        env[name] = env[name.lower()] = DEAD_PROXY
    return env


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


# What Iraclis needs from its calibration databases to extract a white-light curve, tested
# on visit iccz30 with the network dead (ADR 0012): (package, home folder, database)
DATABASES = (('iraclis', '.iraclis', 'hstwfc3'),
             ('pylightcurve', '.pylightcurve4', 'ephemerides'))
MANIFEST = 'calibration.json'
ATTEMPTS = 3
EXPORT_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_iraclis_export.py')


def package_directories(python, home):
    '''
    The folders of the iraclis and pylightcurve packages in the interpreter `python`,
    found without importing them (importing Iraclis starts its downloads). Returns a dict
    of name to folder; raises ValueError if either is missing.
    '''
    code = ("import importlib.util as u\n"
            "for n in ('iraclis', 'pylightcurve'):\n"
            "    s = u.find_spec(n)\n"
            "    print(n, s.submodule_search_locations[0] if s else '')\n")
    try:
        out = subprocess.run([str(python), '-I', '-c', code], env=contained_environment(home),
                             capture_output=True, text=True, timeout=120, check=True).stdout
    except (OSError, subprocess.SubprocessError) as e:
        raise ValueError(f'Cannot run {python}: {e}')
    found = dict(line.split(None, 1) if len(line.split()) == 2 else (line.strip(), '')
                 for line in out.splitlines() if line.strip())
    missing = [n for n in ('iraclis', 'pylightcurve') if not found.get(n)]
    if missing:
        raise ValueError(f'{python} has no {" or ".join(missing)}. Install Iraclis there '
                         '(pip install iraclis) and pass that interpreter as iraclis_python.')
    return found


def check_content(path):
    '''
    Raise ValueError unless the downloaded file at `path` looks like what its name says:
    FITS files start with SIMPLE, pickles load under the numpy allowlist, and anything
    else must not be a web page (a Dropbox interstitial would otherwise be trusted).
    '''
    path = str(path)
    with open(path, 'rb') as f:
        head = f.read(512)
    if not head:
        raise ValueError(f'{path} is empty.')
    if path.endswith('.fits'):
        if not head.startswith(b'SIMPLE'):
            raise ValueError(f'{path} is not a FITS file.')
    elif path.endswith('.pickle'):
        with open(path, 'rb') as f:
            load_restricted(f.read(), NUMPY_GLOBALS)
    elif head.lstrip()[:1] == b'<':
        raise ValueError(f'{path} is a web page, not data.')


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _download(session, url, path):
    '''
    Stream `url` over verified TLS into `path` (certificate checking is never turned off).
    Retries ATTEMPTS times, then raises ValueError.
    '''
    import requests
    tmp = str(path) + '.part'
    for attempt in range(ATTEMPTS):
        try:
            with session.get(url, stream=True, timeout=60) as r:
                r.raise_for_status()
                with open(tmp, 'wb') as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            os.replace(tmp, path)
            return
        except (OSError, requests.RequestException) as e:
            if attempt == ATTEMPTS - 1:
                raise ValueError(f'Cannot download {url}: {e}')


def prepare_calibration(home, packages, session=None):
    '''
    Put the calibration files Iraclis needs into `home` (the HOME it will run with), in
    the layout Iraclis and pylightcurve check for, fetching what is missing over verified
    TLS (`session`, a requests.Session by default).

    `packages` maps 'iraclis' and 'pylightcurve' to their folders. Each database's
    manifest is read with load_restricted (no globals), each file is checked
    (check_content) and its SHA-256 is recorded in home/calibration.json the first time
    it is fetched; later runs refuse a file whose hash has changed. There are no upstream
    hashes, so this is trust on first use. Returns the number of files fetched.
    '''
    import requests
    session = session or requests.Session()
    home = os.fspath(home)
    os.makedirs(home, exist_ok=True)
    record_path = os.path.join(home, MANIFEST)
    record = json.load(open(record_path)) if os.path.exists(record_path) else {}
    fetched = 0
    for package, folder, name in DATABASES:
        root = os.path.join(home, folder)
        os.makedirs(root, exist_ok=True)
        builtin = open(os.path.join(packages[package], '__databases__.pickle'), 'rb').read()
        version = '.'.join(open(os.path.join(packages[package], '__version__.txt'))
                           .read().strip().split('.')[:2])
        link = load_restricted(builtin)[version][name]
        with open(os.path.join(root, '__databases__.pickle'), 'wb') as f:
            f.write(builtin)
        manifest_path = os.path.join(root, name + '.pickle')
        if not os.path.exists(manifest_path):
            _download(session, link, manifest_path)
        try:
            manifest = load_restricted(open(manifest_path, 'rb').read())
            manifest['files']
        except (ValueError, pickle.UnpicklingError, EOFError, KeyError, TypeError) as e:
            os.remove(manifest_path)
            raise ValueError(f'The {name} manifest from {link} is not usable: {e}')
        # Iraclis resets a database whose link file differs from the one it expects
        for suffix, text in (('_old.pickle', None), ('_link.txt', link)):
            target = os.path.join(root, name + suffix)
            if text is None:
                with open(manifest_path, 'rb') as src, open(target, 'wb') as dst:
                    dst.write(src.read())
            else:
                with open(target, 'w') as f:
                    f.write(text)
        os.makedirs(os.path.join(root, name), exist_ok=True)
        for item in manifest['files'].values():
            path = os.path.join(root, item['local_path'])
            key = f'{folder}/{item["local_path"]}'
            if os.path.exists(path) and key in record:
                if _sha256(path) != record[key]['sha256']:
                    raise ValueError(f'{path} has changed since it was fetched; delete it '
                                     'to fetch it again.')
                continue
            if not os.path.exists(path):
                os.makedirs(os.path.dirname(path), exist_ok=True)
                _download(session, item['link'], path)
            try:
                check_content(path)
            except ValueError:
                os.remove(path)
                raise
            record[key] = dict(sha256=_sha256(path), url=item['link'])
            fetched += 1
        with open(record_path, 'w') as f:
            json.dump(record, f, indent=1, sort_keys=True)
    return fetched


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

    from .missions.jwst import _host_name
    from .prior_builder import PriorBuilder

    builder = PriorBuilder(exoplanet, archive=archive)
    builder.match_name()
    builder.build()
    name = builder.exoplanet
    result = Observations.query_criteria(obs_collection='HST', instrument_name='WFC3/IR',
                                         filters=GRISM, target_name=_host_name(name) + '*')
    if len(result) == 0:
        raise ValueError(f'MAST has no WFC3/IR {GRISM} observations of {name}.')
    table = result['obs_id', 'filters', 't_min', 't_max', 'proposal_id'].to_pandas()
    kept, left_out = select_visits(table, builder.t0, builder.P, builder.t14)
    if visits is not None:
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


def run_iraclis(python, home, workdir, visit):
    '''
    Reduce one downloaded visit and write workdir/<visit>.csv and <visit>.json (see
    _iraclis_export.py). Iraclis runs with `python` in contained_environment(home), in
    `workdir` with relative names (its parameter file cannot hold a path with a space);
    its output is in workdir/iraclis_<visit>.log. Raises ValueError if it fails.
    '''
    env = contained_environment(home)
    params = f'params_{visit}.txt'
    folder = f'visit_{visit}'
    with open(os.path.join(workdir, params), 'w') as f:
        f.write(parameters_text(folder))
    code = f'import iraclis; iraclis.process_visit(parameters_file={params!r})'
    with open(os.path.join(workdir, f'iraclis_{visit}.log'), 'w') as log:
        for command in ([str(python), '-I', '-c', code],
                        [str(python), '-I', EXPORT_SCRIPT, folder, f'{visit}.csv',
                         f'{visit}.json']):
            done = subprocess.run(command, cwd=workdir, env=env, stdout=log,
                                  stderr=subprocess.STDOUT)
            if done.returncode:
                raise ValueError(f'Iraclis failed on {visit} (exit {done.returncode}); see '
                                 f'{os.path.join(workdir, f"iraclis_{visit}.log")}.')


def assemble(workdir, visits, name='wfc3'):
    '''
    Join the per-visit csv files into workdir/visits.csv (a Visit column numbers them in
    the order given) and write workdir/external_curves.json, one entry with
    systematics 'wfc3' (ADR 0009, 0011). The band is Iraclis' white-light band, which
    has to be the same for every visit. Returns the path of the json.
    '''
    from pandas import concat, read_csv
    frames, bands = [], set()
    for i, visit in enumerate(visits):
        frame = read_csv(os.path.join(workdir, f'{visit}.csv'))
        frames.append(frame.assign(Visit=i))
        band = json.load(open(os.path.join(workdir, f'{visit}.json')))
        bands.add((band['lower'], band['upper']))
    if len(bands) != 1:
        raise ValueError(f'the visits were reduced in different bands: {sorted(bands)}')
    (lower, upper), = bands
    concat(frames).to_csv(os.path.join(workdir, 'visits.csv'), index=False)
    entry = dict(path='visits.csv', format='csv', time_system='BJD_TDB', systematics='wfc3',
                 name=name, filter=[lower / 10, upper / 10],
                 columns=dict(time='Time', flux='Flux', error='Flux_err', epoch='Visit',
                              scan='ScanDirection'))
    path = os.path.join(workdir, 'external_curves.json')
    with open(path, 'w') as f:
        json.dump([entry], f, indent=1)
    return path


def reduce_hst(exoplanet, iraclis_python, folder=None, cache=None, archive='nasa',
               visits=None):
    '''
    Find, download and reduce a planet's WFC3/IR G141 transit visits, ready to fit.

        >>> path = reduce_hst('wasp43b', '/path/to/iraclis-env/bin/python')
        >>> firefly('wasp43b', mission='external', external_curves=path)

    Iraclis is not a dependency: install it (pip install iraclis) in an environment of
    your own and pass that interpreter. Firefly fetches the calibration files it needs
    over verified TLS into `cache` and runs Iraclis with the network closed (ADR 0012).
    About 530 MB are fetched the first time, and each visit is about 200 MB.

    Parameters
    ----------
    exoplanet : str
        Planet name, matched to the archive as in firefly().
    iraclis_python : str
        The python interpreter of the environment where Iraclis is installed.
    folder : str
        Where the visits and curves go; default firefly/<planet> HST.
    cache : str
        The calibration files' home; default ~/.cache/firefly/iraclis.
    archive : str
        The archive for the ephemeris that selects the visits.
    visits : list of str
        Use these visits (for example ['iccz30', 'iccz31']) instead of choosing.

    Returns
    -------
    The path of the external curves json, to pass to firefly(mission='external', ...).
    '''
    from rich import print
    cache = os.path.abspath(os.path.expanduser(cache or '~/.cache/firefly/iraclis'))
    os.makedirs(cache, exist_ok=True)
    packages = package_directories(iraclis_python, cache)
    name, kept, proposals = find_visits(exoplanet, archive=archive, visits=visits)
    if not kept:
        raise ValueError(f'No {GRISM} visit of {name} holds a whole transit.')
    workdir = os.path.abspath(folder or os.path.join('firefly', f'{name} HST'))
    os.makedirs(workdir, exist_ok=True)
    names = [v['visit'] for v in kept]
    print(f'Calibration files: {prepare_calibration(cache, packages)} fetched into {cache}')
    for v in kept:
        visit = v['visit']
        if os.path.exists(os.path.join(workdir, f'{visit}.csv')):
            print(f'{visit}: already reduced')
            continue
        raw = os.path.join(workdir, f'visit_{visit}', 'raw_data')
        if not os.path.isdir(raw) or not os.listdir(raw):
            print(f'{visit}: {download_visit(workdir, visit, proposals[visit])} files downloaded')
        check_download(workdir, visit, v['exposures'])
        print(f'{visit}: reducing')
        run_iraclis(iraclis_python, cache, workdir, visit)
    return assemble(workdir, names)
