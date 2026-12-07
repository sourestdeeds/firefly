"""
Run one parity case against whichever `firefly` package is in <pkgdir>.

    python -I driver.py <pkgdir> <case> <workdir>

Everything outside Firefly is faked at the third-party boundary (TransitFit's
run_retrieval, MAST, downloads, input()), before Firefly is imported, so the same
driver works however Firefly is organised inside. What happened is written to
<workdir>: record/ holds what TransitFit received, result.txt what was returned or
raised, and every file Firefly produced stays where it was written.
"""
import builtins
import io
import json
import os
import random
import shutil
import sys
import warnings
from pathlib import Path

PKGDIR, CASE, WORK = sys.argv[1], sys.argv[2], Path(sys.argv[3]).resolve()
HERE = Path(__file__).resolve().parent
RECORD = WORK / 'record'
RECORD.mkdir(parents=True, exist_ok=True)
os.chdir(WORK)
sys.path.insert(0, PKGDIR)
warnings.simplefilter('ignore')

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
import requests
import transitfit
from astropy.table import Table
from astroquery.mast import Observations

random.seed(1234)
np.random.seed(1234)

# Cached archives, fresh enough that nothing is downloaded
(WORK / 'firefly/data').mkdir(parents=True, exist_ok=True)
for f in (HERE / 'fixtures').glob('*.csv.gz'):
    shutil.copyfile(f, WORK / 'firefly/data' / f.name)


def _no_network(*a, **k):
    # Firefly catches Exception around downloads, so leave a mark first
    with open(RECORD / 'network.txt', 'a') as f:
        f.write(f'{a[:1]}\n')
    raise AssertionError(f'unexpected network access: {a[:1]}')


import urllib.request
urllib.request.urlopen = _no_network
requests.get = _no_network

nasa = pd.read_csv(HERE / 'fixtures/nasa.csv.gz').set_index('pl_name')


def _transit(time, planet):
    """A box-shaped transit with noise, at the archive ephemeris."""
    s = nasa.loc[planet]
    phase = ((time - s['pl_tranmid'] + s['pl_orbper'] / 2) % s['pl_orbper']) - s['pl_orbper'] / 2
    flux = np.where(np.abs(phase) < s['pl_trandur'] / 48, 0.98, 1.0)
    return flux + np.random.RandomState(len(time)).normal(0, 1e-3, time.size)


# ---- MAST -------------------------------------------------------------------
class _Result:
    def __init__(self, df):
        self.df = df

    def to_pandas(self):
        return self.df.copy()


def _planet_for(tic_or_name):
    text = str(tic_or_name)
    for name, row in nasa.iterrows():
        if str(row['tic_id']).replace('TIC ', '') == text or name.split()[0] in text:
            return name
    raise KeyError(text)


def query_criteria(**kw):
    if kw.get('obs_collection') == 'JWST':
        if 'obs_id' in kw:
            return Table({'obs_id': [kw['obs_id']]})
        host = kw['target_name'].rstrip('*')
        rows = [] if CASE == 'jwst_none' else [
            (f'jw_{host}_niriss', host, 'NIRISS/SOSS', 'CLEAR;GR700XD', 9.0, 59000.0, 1),
            (f'jw_{host}_miri', host, 'MIRI/SLITLESS', 'P750L', 10.0, 59000.0, 2),
            (f'jw_{host}_unknown', host, 'FGS', 'NONE', 10.0, 59000.0, 3),
            (f'jw_{host}_private', host, 'MIRI/SLITLESS', 'P750L', 10.0, 99000.0, 4),
        ]
        if CASE.endswith('_gaps') and CASE != 'priors_gaps':
            rows.append((f'jw_{host}_niriss2', host, 'NIRISS/SOSS', 'CLEAR;GR700XD',
                         9.0, 59000.0, 5))
        return _Result(pd.DataFrame(rows, columns=[
            'obs_id', 'target_name', 'instrument_name', 'filters', 't_exptime',
            't_obs_release', 'proposal_id']))
    tic = kw['target_name']
    if CASE == 'tess_no_products':
        rows = []
    else:
        rows = [(f'tess-s{sector:04d}-{tic}', tic, f'mast:TESS/{tic}_s{sector}_lc.fits',
                 120.0, 'SPOC', 'TESS', sector) for sector in (
            range(8, 0, -1) if CASE.startswith('tess_ttv_twice') else (2, 1))]
    return _Result(pd.DataFrame(rows, columns=[
        'obs_id', 'target_name', 'dataURL', 't_exptime', 'provenance_name',
        'project', 'sequence_number']))


def get_product_list(o):
    obs_id = o['obs_id'][0]
    if CASE in ('jwst_gaps', 'joint_gaps') and obs_id.endswith('_miri'):
        # its filter is registered, but the observation has no curve
        return Table({'obs_id': [obs_id], 'productFilename': [f'{obs_id}_x1dints.fits']})
    return Table({'obs_id': [obs_id, obs_id],
                  'productFilename': [f'{obs_id}_x1dints.fits', f'{obs_id}_whtlt.ecsv']})


def download_products(products, download_dir):
    obs_id = products['obs_id'][0]
    planet = _planet_for(obs_id)
    s = nasa.loc[planet]
    mid = s['pl_tranmid'] + (1207 if obs_id.endswith('2') else 1200) * s['pl_orbper']
    jd = np.linspace(mid - 0.12, mid + 0.12, 600)
    flux = _transit(jd, planet) * 5e6
    path = Path(download_dir) / f'{obs_id}_whtlt.ecsv'
    path.parent.mkdir(parents=True, exist_ok=True)
    col = 'whitelight_flux_order_1' if 'niriss' in obs_id else 'whitelight_flux'
    Table({'BJD_TDB': jd - 2400000.5, col: flux}).write(path, overwrite=True)
    return Table({'Local Path': [str(path)]})


Observations.query_criteria = query_criteria
Observations.get_product_list = get_product_list
Observations.download_products = download_products

_real_read = Table.read


def _read(source, *a, **k):
    if isinstance(source, str) and source.startswith('https://mast'):
        stem = source.rsplit('/', 1)[1]
        tic, sector = stem.split('_s')[0], int(stem.split('_s')[1].split('_')[0])
        planet = _planet_for(tic)
        s = nasa.loc[planet]
        n0 = 900 + (3 if CASE.startswith('tess_ttv_twice') else 10) * sector
        times = []
        for n in range(n0, n0 + 3):  # three transits per sector
            mid = s['pl_tranmid'] + n * s['pl_orbper']
            times.append(np.arange(mid - 0.3, mid + 0.3, 120 / 86400))
        jd = np.concatenate(times)
        flux = _transit(jd, planet) * 1e4
        quality = np.zeros(jd.size, dtype=int)
        quality[::97] = 128  # manual exclude
        quality[::89] = 4096  # removed by the 'hard' mask only
        return Table({'TIME': jd - 2457000, 'PDCSAP_FLUX': flux,
                      'PDCSAP_FLUX_ERR': np.full(jd.size, 10.0), 'QUALITY': quality})
    return _real_read(source, *a, **k)


Table.read = _read

if CASE.startswith('retry'):
    # astropy always fails on MAST; requests works on the third try (or never)
    import time as _time
    _time.sleep = lambda s: print(f'sleep {s}')
    _served = {}

    def _read_failing(source, *a, **k):
        if isinstance(source, str) and source.startswith('https://mast'):
            raise OSError('certificate verify failed')
        if isinstance(source, io.BytesIO):
            return _read(source.getvalue().decode())
        return _read(source, *a, **k)

    def _get(url, timeout=None):
        _served[url] = _served.get(url, 0) + 1
        if CASE == 'retry_never' or _served[url] < 3:
            raise requests.ConnectionError(f'attempt {_served[url]} timeout={timeout}')

        class R:
            content = url.encode()
            raise_for_status = staticmethod(lambda: None)
        return R

    Table.read = _read_failing
    requests.get = _get


# ---- TransitFit ---------------------------------------------------------------
def _clean(value):
    if isinstance(value, str):
        return value.replace(str(WORK), '<WORK>').replace(PKGDIR, '<PKG>')
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


calls = []


def run_retrieval(data_files, priors, filter_info=None, **kwargs):
    n = len(calls)
    calls.append(1)
    out = RECORD / f'call{n}'
    (out / 'curves').mkdir(parents=True)
    (out / 'kwargs.json').write_text(json.dumps(
        {k: _clean(v) for k, v in sorted(kwargs.items())}, indent=1, default=repr)
        + '\n' + json.dumps([_clean(data_files), _clean(priors), _clean(filter_info)]))
    for label, path in [('data', data_files), ('priors', priors), ('filters', filter_info)]:
        (out / f'{label}.csv').write_text(_clean(Path(path).read_text()))
    data = pd.read_csv(data_files)
    for i, row in data.iterrows():
        shutil.copyfile(row['Path'], out / 'curves' / f'{i:03d}.csv')
    if CASE == 'exception':
        raise RuntimeError('boom from the fake TransitFit')
    if CASE == 'interrupt':
        raise KeyboardInterrupt
    _write_outputs(data, pd.read_csv(priors), kwargs)


def _write_outputs(data, priors, kwargs):
    results = Path(kwargs['results_output_folder'])
    curves = Path(kwargs['final_lightcurve_folder'])
    plots = Path(kwargs['plot_folder']) / 'folded_curves/with_errorbars'
    for d in (results / 'quicksaves', results / 'filter_0_parameters/quicksaves', curves, plots):
        d.mkdir(parents=True, exist_ok=True)
    (results / 'quicksaves/q.pkl').write_text('x')
    p = priors.set_index('Parameter')
    P = float(p.loc['P', 'Input_A'])
    t0 = float(p.loc['t0', 'Input_A'])
    rows = []

    def add(name, best, err, f='-', e='-'):
        rows.append([name, '-' if f == '-' else 0, f, e, best, err])

    add('P', P, 1e-6)
    if kwargs.get('allow_ttv'):
        for e in data['Epochs']:
            add('t0', t0 + 1e-3 * np.sin(e), 2e-4 + 1e-5 * e, 0, e)
    else:
        add('t0', t0, 2e-4)
    for name, best, err in [('a/AU', 0.048, 1e-3), ('a/r*', 11.4, 0.05),
                            ('inc', 87.7, 0.1), ('ecc', 0, '-'), ('w', 90, '-')]:
        add(name, best, err)
    for f in sorted(data['Filter'].unique()):
        for name, best, err in [('rp/r*', 0.14 + 0.001 * f, 2e-4), ('q0', 0.2, 0.01),
                                ('q1', 0.3, 0.01), ('u0', 0.25, 0.02), ('u1', 0.15, 0.02)]:
            add(name, best, err, f)
    pd.DataFrame(rows, columns=['Parameter', 'Telescope', 'Filter', 'Epoch', 'Best', 'Error']
                 ).to_csv(results / 'Complete_results.csv', index=False)
    for i, row in data.iterrows():
        if CASE == 'tess_no_density' and i == 0:
            continue
        lc = pd.read_csv(row['Path'])
        n = round((lc['Time'].median() - t0) / P)
        phase = (lc['Time'] - t0 - n * P) / P
        model = np.where(np.abs(phase) < 0.01, 0.98, 1.0)
        med = lc['Flux'].median()
        pd.DataFrame({'Time': lc['Time'], 'Phase': phase,
                      'Normalised flux': lc['Flux'] / med,
                      'Flux uncertainty': lc['Flux_err'] / med,
                      'Best fit curve': model}).to_csv(
            curves / f"t0_f{row['Filter']}_e{row['Epochs']}_detrended.csv", index=False)
    for f in sorted(data['Filter'].unique()):
        if not (CASE == 'jwst' and f == 1):  # one missing plot exercises the warning
            (plots / f'filter_{f}.png').write_bytes(b'fake plot %d' % f)


transitfit.run_retrieval = run_retrieval
# Importing from the submodule would reach the real sampler: make that loud
import transitfit._pipeline


def _wrong_import(*a, **k):
    with open(RECORD / 'network.txt', 'a') as f:
        f.write('real run_retrieval was imported\n')
    raise AssertionError('import run_retrieval from transitfit, not a submodule')


transitfit._pipeline.run_retrieval = _wrong_import

if CASE.endswith('_pandas2'):
    # fit_ttv=True and oc_fold() fail under pandas 3. Restoring three old pandas
    # behaviours lets the code behind those failures run and be compared.
    _mean = pd.DataFrame.mean
    pd.DataFrame.mean = lambda self, *a, **k: _mean(self, *a, **{'numeric_only': True, **k})
    _item = pd.Series.__getitem__

    def _getitem(self, key):
        if type(key) is int and not pd.api.types.is_integer_dtype(self.index):
            return self.iloc[key]
        return _item(self, key)

    pd.Series.__getitem__ = _getitem
    _values = pd.Series.values.fget
    pd.Series.values = property(lambda self: np.array(_values(self))
                                if self.dtype.kind in 'fi' else _values(self))
_answers = iter(['no', 'q'] if CASE == 'manual_quit' else ['y'])
builtins.input = lambda prompt='': (print(prompt), next(_answers))[1]

if CASE.endswith('_no_perr'):
    # no period uncertainty in the archive: the multi-mission P prior is fixed
    _df = pd.read_csv(WORK / 'firefly/data/nasa.csv.gz')
    _df['pl_orbpererr1'] = np.nan
    _df.to_csv(WORK / 'firefly/data/nasa.csv.gz', index=False)

# ---- the cases ----------------------------------------------------------------
import firefly as ff

assert Path(ff.__file__).resolve().is_relative_to(Path(PKGDIR).resolve()), ff.__file__

# ADR 0004 centres the TESS priors on the data. The fake TransitFit echoes the
# priors back, so that step would change every TESS result; switch it off here so
# the rest of the TESS pipeline is still compared. tests/test_bugfixes.py covers it.
try:
    from firefly.retrieval import TessRetrieval
    TessRetrieval.adapt_priors = lambda self, curves: None
except ImportError:
    pass            # the old package has no TessRetrieval

# ADR 0006 crops the density plot symmetrically in phase. Put the old crop, by
# number of points, back so the plots and statistics are still compared.
try:
    import firefly.results as _results
    import numpy as _np

    def _crop_by_index(df, margin=2.5):
        fit = df['Best fit curve']
        mask = _np.ma.masked_values(fit, 1.).mask
        loc = _np.where(mask == False)
        window = int(len(loc[0]) * margin)
        if window == 0:
            start, stop = 0, len(fit)
        try:
            if (loc[0][0] + window > len(fit)) or (loc[0][0] - window < 0) or mask.all():
                start, stop = 0, len(fit)
        except Exception:
            pass
        else:
            start, stop = loc[0][0] - window, loc[0][-1] + window
            if start < 0:
                start, stop = 0, len(fit)
        mask[start:stop] = False
        return df[~mask]

    _results.near_transit = _crop_by_index
except (ImportError, AttributeError):
    pass

FIT = dict(walks=5, slices=2, nlive=20, cache=False)
# The current code measures an ephemeris from the curves (ADR 0015) and the old code does not,
# so the comparison runs it with the archive's priors; the data ephemeris has its own tests.
import inspect
NEW = {'data_ephemeris': False} if 'data_ephemeris' in inspect.signature(ff.firefly).parameters \
    else {}


def fit(target='wasp39b', **kw):
    return lambda: ff.firefly(target, **{**FIT, **NEW, **kw})


def priors_case(archive):
    def run():
        out = [ff.priors('wasp39b', archive=archive)]
        out.append(ff.priors('WASP-39 b', archive=archive, user=False))
        return out
    return run


def tess_lists():
    return [ff.tess(), ff.tess(archive='nasa', survey='WASP')]


def target_builders():
    ff.gen_tess()
    ff.tess_candidate()


def mast_table():
    return ff.mast('wasp39b')


def oc_plot():
    import matplotlib.pyplot as plt
    e = np.arange(12)
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': e,
                  'Best': 2458000 + 1e-3 * np.sin(e), 'Error': 2e-4 + 1e-5 * e}
                 ).to_csv('Complete_Results.csv', index=False)
    ff.oc(2458000, 1e-4)
    plt.close('all')


def folded_oc():
    import matplotlib.pyplot as plt
    e = np.arange(12)
    os.makedirs('firefly/X b/curves', exist_ok=True)
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': e,
                  'Best': 2458000 + 1e-3 * np.sin(e), 'Error': 2e-4 + 1e-5 * e}
                 ).to_csv('firefly/X b/Complete_results.csv', index=False)
    paths = []
    for i in e:
        path = f'firefly/X b/curves/{i}.csv'
        pd.DataFrame({'Time': [2458000 + 3.0 * (2 * i) - 0.1, 2458000 + 3.0 * (2 * i) + 0.1]}
                     ).to_csv(path, index=False)
        paths.append(path)
    pd.DataFrame({'Path': paths, 'Epochs': e}).to_csv('firefly/X b/data_paths.csv', index=False)
    stats = [ff.oc_fold(2458000, 1e-4, 3.0, file='firefly/X b/Complete_results.csv',
                        exoplanet='X b', longterm=long) for long in (True, False)]
    plt.close('all')
    return stats


def priors_gaps():
    """Missing values and every eccentric argument-of-periastron range."""
    path = 'firefly/data/nasa.csv.gz'
    df = pd.read_csv(path).set_index('pl_name')
    df.loc['WASP-18 b', ['pl_orbeccen', 'st_meterr1', 'st_met', 'st_logg', 'pl_trandur']] = [
        np.nan, np.nan, 0.1, np.nan, np.nan]
    df.loc['WASP-43 b', ['st_met', 'pl_orblper']] = [0, 0]
    for name, w in [('WASP-39 b', 200), ('WASP-100 b', 300), ('WASP-126 b', 45)]:
        df.loc[name, ['pl_orbeccen', 'pl_orblper']] = [0.1, w]
    df.reset_index().to_csv(path, index=False)
    spear = Path(ff.__file__).parent / 'data/spear.csv'
    s = pd.read_csv(spear)
    s.loc[s.pl_name == 'WASP-18 b', ['pl_orbeccen', 'pl_orblper', 'pl_orblpererr1']] = [0.1, 45, 3]
    s.to_csv(spear, index=False)
    out = []
    for name in ['wasp18b', 'wasp43b', 'wasp39b', 'wasp100b', 'wasp126b']:
        out.append(ff.priors(name, archive='nasa'))
        out.append(ff.priors('WASP-' + name[4:-1] + ' b', archive='nasa', user=False))
    if CASE.endswith('_pandas2'):
        out.append(ff.priors('WASP-18 b', archive='spearnet', user=False))
    return out


def priors_unknown():
    ff.priors('wasp39b', archive='nasa')
    return ff.priors('Nope b', archive='nasa', user=False)


def priors_unloaded():
    return ff.priors('WASP-39 b', archive='nasa', user=False)


CASES = {
    'tess': fit(),
    'tess_sample_hard': fit(curve_sample=0.5, bitmask='hard', clean=False),
    'tess_eu_nomask': fit(archive='eu', bitmask='none'),
    'tess_manual': fit(auto=False),
    'manual_quit': fit(auto=False),
    'tess_ttv': fit('wasp18b', fit_ttv=True),
    'tess_ttv_pandas2': fit('wasp18b', fit_ttv=True),
    'tess_ttv_twice_pandas2': lambda: [fit('wasp18b', fit_ttv=True)(),
                                       fit('wasp126b', fit_ttv=True)()],
    'tess_twice': lambda: [fit()(), fit('wasp18b', clean=False)()],
    'tess_no_products': fit(),
    'tess_ignored_args': fit(error_scaling=True, ldtk_uncertainty_multiplier=3.0),
    'jwst': fit(mission='jwst'),
    'jwst_filtered': fit(mission=['JWST'], jwst_instruments=['miri'], error_scaling=False,
                         ldtk_uncertainty_multiplier=2.0, nprocs=2, clean=False),
    'jwst_none': fit(mission='jwst'),
    'jwst_ttv': fit(mission='jwst', fit_ttv=True),
    'joint': fit(mission=['tess', 'jwst'], curve_sample=0.4),
    'jwst_gaps': fit(mission='jwst'),
    'joint_reversed': fit(mission=['jwst', 'tess']),
    'joint_no_perr': fit(mission=['tess', 'jwst']),
    'tess_no_density': fit(),
    'tess_limits': fit(detrending_limits=[[-10, 10]], detrending_list=[['nth order', 1]]),
    'jwst_limits': fit(mission='jwst', detrending_limits=[[-2, 2]]),
    'tess_no_transits': fit(cutoff=0.0001, window=0.0001),
    'joint_gaps': fit(mission=['tess', 'jwst'], curve_sample=0.6),
    'jwst_no_match': fit(mission='jwst', jwst_instruments=['nircam']),
    'exception': fit(),
    'interrupt': fit(),
    'bad_sample': fit(curve_sample=2),
    'bad_mission': fit(mission='hst'),
    'inexact_name': fit('wasp 39'),
    'priors_nasa': priors_case('nasa'),
    'priors_eu': priors_case('eu'),
    'priors_org': priors_case('org'),
    'priors_all': priors_case('all'),
    'priors_spearnet': lambda: [ff.priors('wasp18b', archive='spearnet'),
                                ff.priors('WASP-18 b', archive='spearnet', user=False)],
    'tess_lists': tess_lists,
    'target_builders': target_builders,
    'mast_table': mast_table,
    'oc': oc_plot,
    'oc_fold': folded_oc,
    'oc_fold_pandas2': folded_oc,
    'priors_gaps': priors_gaps,
    'priors_gaps_pandas2': priors_gaps,
    'priors_unknown': priors_unknown,
    'priors_unloaded': priors_unloaded,
    'retry_ok': fit(),
    'retry_never': fit(),
}


def _describe(value):
    if isinstance(value, (list, tuple)):
        return '[' + ',\n'.join(_describe(v) for v in value) + ']'
    if isinstance(value, pd.DataFrame):
        return value.to_string(float_format=repr) + '\n' + value.dtypes.to_string()
    if isinstance(value, pd.Series):
        return value.to_string(float_format=repr) + f'\ndtype {value.dtype}'
    return repr(value)


try:
    outcome = 'returned ' + _describe(CASES[CASE]())
except BaseException as e:
    outcome = f'raised {type(e).__name__}: {e}'
    cause = e.__context__
    while cause is not None:
        outcome += f'\n  while handling {type(cause).__name__}: {cause}'
        cause = cause.__context__
(WORK / 'result.txt').write_text(_clean(outcome) + f'\nTransitFit calls: {len(calls)}\n')
