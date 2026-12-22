"""
Light curves the user supplies: ground telescopes, HST, anything already reduced.

The data are described by a list of entries (dicts, or a JSON file holding such a
list). Each entry names a file, how to read its columns, its time system and the
band of each filter in it. See ExternalMission for the fields.
"""
import json
import os
import re

import numpy as np
from pandas import DataFrame, read_csv
from pandas import isna as pd_isna

from .. import supersample
from ..console import say
from ..utils.text import ranges
from .base import Mission, scatter

# The time systems that can be used as they are. Others would need the target's
# position and the observatory's, and have not been tested against published times.
TIME_SYSTEMS = ('BJD_TDB',)
FORMATS = ('csv', 'mrt')
# Column names of a csv written by Firefly or TransitFit
DEFAULT_COLUMNS = {'time': 'Time', 'flux': 'Flux', 'error': 'Flux err'}
COLUMN_KEYS = ('time', 'flux', 'error', 'epoch', 'filter')
ENTRY_FIELDS = {'path', 'format', 'time_system', 'time_offset', 'columns', 'filter',
                'filters', 'detrended', 'name', 'exposure', 'systematics'}   # 'systematics' is known only to be refused (ADR 0032)
# A Julian date in the years 1700 to 2100: anything else is an offset time
JD_RANGE = (2.3e6, 2.5e6)
# An `exposure` of more than this many time steps of the file is refused: it is probably in seconds. Curves of several telescopes at once can overlap, so it is not 1.
MAX_STEPS = 5


def load_entries(spec):
    '''
    The list of entries described by `spec`.

    `spec` is a list of dicts, or the path of a JSON file holding one; relative
    paths in a JSON file (the data file and any filter profile files) are taken
    relative to that file. Returns a list of dicts.

    Raises
    ------
    ValueError
        If the JSON file cannot be read or does not hold a list of objects.
    '''
    if spec is None:
        return []
    folder = None
    if isinstance(spec, (str, os.PathLike)):
        folder = os.path.dirname(os.path.abspath(spec))
        try:
            with open(spec) as f:
                spec = json.load(f)
        except (OSError, json.JSONDecodeError) as e:
            raise ValueError(f'Cannot read the external curves file {spec}: {e}') from e
    if isinstance(spec, dict):
        spec = [spec]
    if not isinstance(spec, (list, tuple)) or not all(isinstance(e, dict) for e in spec):
        raise ValueError('external_curves must be a list of dicts or the path of a '
                         'JSON file holding one.')
    entries = [dict(e) for e in spec]
    if folder:      # paths in a JSON file are relative to that file
        def resolve(p):
            if isinstance(p, dict) and isinstance(p.get('profile'), str):
                return {**p, 'profile': resolve(p['profile'])}
            return p if not isinstance(p, str) or os.path.isabs(p) \
                else os.path.join(folder, p)
        for e in entries:
            if 'path' in e:
                e['path'] = resolve(e['path'])
            if 'filter' in e:
                e['filter'] = resolve(e['filter'])
            if isinstance(e.get('filters'), dict):
                e['filters'] = {k: resolve(v) for k, v in e['filters'].items()}
    return entries


def read_table(entry):
    '''
    Read the data file of one entry.

    `entry` is a checked entry dict. Returns a dict of numpy arrays: `time`
    (with `time_offset` added), `flux`, `error`, and `epoch` and `filter` (None
    when the file has no such column), with rows that have a missing value
    removed, in time order.

    Raises
    ------
    ValueError
        If a column named in `entry['columns']` is not in the file, or the times
        are not Julian dates once `time_offset` is added.
    '''
    columns = {**DEFAULT_COLUMNS, **entry.get('columns', {})}
    path = entry['path']
    if entry['format'] == 'mrt':
        from astropy.table import Table
        table = Table.read(path, format='ascii.mrt').to_pandas()
    else:
        table = read_csv(path)
    missing = [columns[k] for k in ('time', 'flux', 'error') if columns[k] not in table]
    wanted = [columns[k] for k in ('epoch', 'filter') if k in columns]
    missing += [c for c in wanted if c not in table]
    if missing:
        raise ValueError(f"{entry['name']}: no column {missing} in {path}; it has "
                         f'{list(table.columns)}. Name the columns in `columns`.')
    keep = table[[columns[k] for k in ('time', 'flux', 'error')]].notna().all(axis=1)
    table = table[keep].sort_values(columns['time'], kind='stable')
    out = {k: table[columns[k]].to_numpy(float) for k in ('time', 'flux', 'error')}
    bad = ~np.isfinite(out['flux']) | ~np.isfinite(out['error']) | (out['error'] <= 0)
    if bad.any():
        raise ValueError(f"{entry['name']}: {int(bad.sum())} of {len(bad)} rows have a flux error that is not positive "
                         'and finite, or a flux that is not finite; TransitFit weights by the error, so fix the file.')
    if len(out['flux']) and np.median(out['flux']) <= 0:
        raise ValueError(f"{entry['name']}: the median flux is not positive, so the curve cannot be normalised.")
    out['time'] = out['time'] + float(entry.get('time_offset', 0))
    if len(out['time']) and not JD_RANGE[0] < out['time'].min() < out['time'].max() < JD_RANGE[1]:
        raise ValueError(
            f"{entry['name']}: after `time_offset` the times run from "
            f"{out['time'].min():.5f} to {out['time'].max():.5f}, which is not a Julian "
            'date. Tables often give BJD minus 2450000 or BTJD (minus 2457000): '
            'set `time_offset` to the number to add.')
    for k in ('epoch', 'filter'):
        out[k] = table[columns[k]].to_numpy() if k in columns else None
    if out['epoch'] is not None and pd_isna(out['epoch']).any():
        raise ValueError(f"{entry['name']}: {int(pd_isna(out['epoch']).sum())} rows have no value in the epoch column "
                         f"{columns['epoch']!r}; every row needs its epoch.")
    return out


UNITS_TO_NM = {'nm': 1.0, 'angstrom': 0.1, 'm': 1e9}
NM_RANGE = (100.0, 30000.0)


def parse_band(band, where, folder):
    '''
    Turn a band description into FilterSet arguments.

    `band` is [low, high] in nm, or a dict
    {'profile': path, 'unit': 'nm' | 'angstrom' | 'm'} for a filter profile csv
    (a header line, then wavelength and transmission). The unit is required: a
    profile in another unit than nm is rewritten in nm in `folder`, since
    TransitFit always reads profile wavelengths as nm. `where` names the entry
    for error messages. Returns (key, low,
    high): a hashable key identifying the band, and what FilterSet.add takes (a
    path goes in `low` with an empty `high`, as for TESS).

    Raises
    ------
    ValueError
        If the band is not one of those (including a bare path, which has no
        unit), a file is missing or has no usable two columns, the unit is
        unknown, or the wavelengths in nm are not between 100 and 30000.
    '''
    if isinstance(band, (str, os.PathLike)):
        raise ValueError(f"{where}: a filter profile needs its wavelength unit, e.g. "
                         f"{{'profile': {str(band)!r}, 'unit': 'nm'}} (one of "
                         f'{sorted(UNITS_TO_NM)}). A unit cannot be told from the '
                         'numbers: an optical profile in angstrom read as nm looks plausible.')
    if isinstance(band, dict):
        unit = band.get('unit')
        if unit not in UNITS_TO_NM or 'profile' not in band:
            raise ValueError(f"{where}: a profile band is {{'profile': path, 'unit': "
                             f'one of {sorted(UNITS_TO_NM)}}}; got {band!r}.')
        band = band['profile']
        if not os.path.isfile(band):
            raise ValueError(f'{where}: the filter profile file {band} does not exist.')
        try:
            profile = read_csv(band, comment='#', header=0).iloc[:, :2].astype(float)
        except (ValueError, IndexError, TypeError):
            raise ValueError(f'{where}: {band} is not a two-column csv of wavelength '
                             'and transmission with one header line.')
        wavelength = profile.iloc[:, 0].to_numpy() * UNITS_TO_NM[unit]
        if not NM_RANGE[0] < np.median(wavelength) < NM_RANGE[1]:
            raise ValueError(f'{where}: the wavelengths of {band} are around '
                             f'{np.median(wavelength):g} nm taking them as {unit}; '
                             'check the unit.')
        key = (os.path.abspath(band), unit)
        if unit == 'nm':
            return key, os.path.abspath(band), ''
        os.makedirs(folder, exist_ok=True)
        converted = os.path.join(folder, re.sub(r'[^A-Za-z0-9_.-]+', '_',
                                                f'{os.path.basename(band)}_nm.csv'))
        DataFrame({'Wavelength (nm)': wavelength, 'Transmission': profile.iloc[:, 1]}
                  ).to_csv(converted, index=False)
        return key, converted, ''
    try:
        low, high = (float(b) for b in band)
    except (TypeError, ValueError):
        low = high = np.nan
    if not low < high:
        raise ValueError(f'{where}: a band is [low, high] in nm with low below high, '
                         f'a filter profile file, or a profile with its unit; got {band!r}.')
    return (low, high), low, high



def external_summary(rows):
    '''
    The lines that say what the external curves were: one per (file, filter), grouped, instead of one per
    epoch. `rows` is a list of dicts with name, label, epoch, points and scatter. Returns a list of strings, empty if there are no curves.
    '''
    if not rows:
        return []
    groups = {}
    for r in rows:
        groups.setdefault((r['name'], r['label']), []).append(r)
    files = sorted({r['name'] for r in rows})
    lines = [f"External curves: {len(rows)} curve{'' if len(rows) == 1 else 's'} in {len(groups)} "
             f"filter{'' if len(groups) == 1 else 's'} from {', '.join(files)}, "
             f"{sum(r['points'] for r in rows)} points."]
    for (name, label), group in groups.items():
        epochs = sorted({int(r['epoch']) for r in group if r['epoch'] is not None})
        sigmas = [r['scatter'] for r in group]
        spread = (f'{min(sigmas):.1e}' if min(sigmas) == max(sigmas)
                  else f'{min(sigmas):.1e} to {max(sigmas):.1e}')
        words = [f"{'' if label is None else f'{label}: '}{len(group)} curve{'' if len(group) == 1 else 's'}"
                 + (f' (epochs {ranges(epochs)})' if epochs else ''),
                 f"{sum(r['points'] for r in group)} points", f'scatter {spread}']
        lines.append('  ' + (f'{name} ' if label is None else '') + ', '.join(words))
    return lines


class ExternalMission(Mission):
    '''
    Light curves from files the user supplies, fitted as more TransitFit filters.

    Each entry (a dict) has:

    - `path`: the data file.
    - `format`: `'csv'` or `'mrt'` (the AAS machine-readable table of a journal).
    - `time_system`: required; only `'BJD_TDB'` is accepted. If the file gives
      BJD minus a constant (2450000, or 2457000 for BTJD), `time_offset` is the
      number to add; it changes nothing else, and times that are still not
      Julian dates are rejected.
    - `columns`: optional map of `time`, `flux`, `error` and, if present in the
      file, `epoch` and `filter` to the file's column names. A csv defaults to
      Firefly's own Time, Flux and Flux err.
    - `filter`: the band of the whole file; or `filters`: a map from each value
      of the file's filter column to its band. A band is [low, high] in nm, or a
      filter profile {'profile': path, 'unit': 'nm' | 'angstrom' | 'm'} (a csv with
      a header line, then wavelength and transmission). The unit is required.
    - `exposure`: optional, the minutes of light in one point (600 s is 10; for binned points, the width of a bin). Over
      supersample.MIN_EXPOSURE the model is integrated over it, as Kepler's is (ADR 0028, 0062). Without it points are taken as
      instants. Curves of one band with different exposures are different filters, since a filter has one.
    - `detrended` (bool, default False: the curves have had their trends
      removed, so TransitFit is told not to detrend) and `name` (default the
      file's name; names must differ).

    With an `epoch` column each (filter, epoch) is one curve, used as it is.
    Without one the file is cut into epochs with the run's ephemeris, as for
    TESS. Curves are normalised by their median either way.

    The limb-darkening uncertainty is inflated by 10 when JWST or HST is in the fit
    (the TransitFit paper treats HST like JWST); other data keep 1 unless
    `ldtk_uncertainty_multiplier` is given. HST WFC3 visits are a mission of their
    own, `mission='hst'` (ADR 0032), and no longer an entry here.
    '''

    name = 'external'
    extra_detrending = {'off': (['off'], [-1, 1])}   # a class default; see __init__

    def __init__(self, exoplanet, exo_folder, entries=None):
        '''
        `entries` is the user's list of dicts or JSON path (see the class).
        They are checked here, so a mistake stops the run before any download.

        Raises
        ------
        ValueError
            For any problem in an entry, or two entries with one name; the
            message names the entry.
        '''
        super().__init__(exoplanet, exo_folder)
        self.entries = [self._check(e, i) for i, e in enumerate(load_entries(entries))]
        names = [e['name'] for e in self.entries]
        for name in set(names):
            if names.count(name) > 1:
                raise ValueError(f"Two external curves entries are called '{name}'; "
                                 'give each its own `name`.')
        self._info = {}         # csv path -> keyword arguments for CurveSet.add
        self._written = {}      # csv path -> (filter value, epoch) that wrote it

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''
        Take the entries from the run settings: `config.external_curves`.
        `exoplanet` and `exo_folder` are as for Mission.
        '''
        return cls(exoplanet, exo_folder, config.external_curves)

    @staticmethod
    def _check(entry, index):
        '''
        The entry with its defaults filled in, or an error.

        `entry` is a dict and `index` its position in the list. Returns a new dict.

        Raises
        ------
        ValueError
            If a field is missing, unknown or unsupported.
        '''
        entry = dict(entry)
        entry.setdefault('name', os.path.basename(str(entry.get('path', f'entry {index}'))))
        where = f"external curves entry '{entry['name']}'"
        unknown = set(entry) - ENTRY_FIELDS
        if unknown:
            raise ValueError(f'{where}: unknown field(s) {sorted(unknown)}; '
                             f'known: {sorted(ENTRY_FIELDS)}.')
        for field in ('path', 'format', 'time_system'):
            if field not in entry:
                raise ValueError(f'{where}: `{field}` is required.')
        if not os.path.isfile(entry['path']):
            raise ValueError(f"{where}: the file {entry['path']} does not exist.")
        if entry['format'] not in FORMATS:
            raise ValueError(f"{where}: format {entry['format']!r}; use one of {FORMATS}.")
        if entry['time_system'] not in TIME_SYSTEMS:
            raise ValueError(f"{where}: time system {entry['time_system']!r} is not "
                             f'supported; use one of {TIME_SYSTEMS}. Convert the times '
                             'to BJD_TDB first: Firefly does not guess the system.')
        if 'systematics' in entry:
            raise ValueError(f"{where}: `systematics` is no longer an external field: HST WFC3 visits are fitted with "
                             "mission='hst' (ADR 0032), which finds and reduces them itself.")
        wrong = set(entry.get('columns', {})) - set(COLUMN_KEYS)
        if wrong:
            raise ValueError(f'{where}: unknown `columns` key(s) {sorted(wrong)}; '
                             f'use {COLUMN_KEYS}.')
        if ('filter' in entry) == ('filters' in entry):
            raise ValueError(f'{where}: give either `filter` (one band for the whole '
                             'file) or `filters` (a map from the file\'s filter column).')
        if 'exposure' in entry:
            minutes = entry['exposure']
            if isinstance(minutes, bool) or not isinstance(minutes, (int, float, np.number)) or not 0 < minutes < np.inf:
                raise ValueError(f'{where}: `exposure` is the minutes of light in one point, a positive number, not {minutes!r}.')
            data = read_table(entry)
            step = ExternalMission._step(data)
            if minutes > MAX_STEPS * step:
                raise ValueError(f'{where}: an `exposure` of {minutes:g} minutes is longer than the {step:.2g} minutes between the points of the file. '
                                 'It is in minutes: is it in seconds?')
        entry['name'] = re.sub(r'[^A-Za-z0-9_.-]+', '_', entry['name'])
        entry['_where'] = where
        return entry

    @staticmethod
    def _step(data):
        '''The time between the points of a file in minutes, the median within each filter of `data` (from read_table); infinite if no filter has two points at different times.'''
        labels = data['filter'] if data['filter'] is not None else np.zeros(len(data['time']))
        steps = np.concatenate([np.diff(np.sort(data['time'][labels == v])) for v in np.unique(labels)] or [[]])
        steps = steps[steps > 0]
        return float(np.median(steps)) * 1440 if len(steps) else np.inf

    def settings(self):
        '''
        The checked entries (paths, bands, units, offsets, detrending) as a list
        of dicts, to be written beside the results. Returns a list.
        '''
        return [{k: v for k, v in e.items() if not k.startswith('_')}
                for e in self.entries]

    def curve_info(self, csv):
        '''
        The telescope, detrending and source epoch recorded for `csv`, a path
        that fetch() or presplit() yielded. Returns a dict.
        '''
        return self._info.get(csv, {})

    def _groups(self, entry, filters):
        '''
        Read one entry and register its filters.

        `entry` is a checked entry and `filters` the run's FilterSet. Returns a
        list of (filter index, filter value, epoch, arrays), one per curve to
        write, where `epoch` is None for a file without an epoch column and
        `arrays` is a dict with time, flux and error.

        Raises
        ------
        ValueError
            If the file has no usable rows, a filter value has no band, or
            `filters` is given for a file with no filter column.
        '''
        where = entry['_where']
        data = read_table(entry)
        if not len(data['time']):
            raise ValueError(f'{where}: no usable rows in {entry["path"]}.')
        if data['filter'] is None:
            if 'filters' in entry:
                raise ValueError(f'{where}: `filters` maps the values of a filter '
                                 'column, but the file has none (name it in `columns`); '
                                 'give `filter` for a single band.')
            values, bands = [None], {None: entry['filter']}
        else:
            values = list(np.unique(data['filter']))
            bands = ({str(v): entry['filter'] for v in values} if 'filter' in entry
                     else {str(k): v for k, v in entry['filters'].items()})
        exposure = entry.get('exposure', 0) / 1440
        exposure = float(exposure) if exposure > supersample.MIN_EXPOSURE else None
        groups = []
        for value in values:
            label = None if value is None else str(value)
            if label not in bands:
                raise ValueError(f'{where}: the file has filter {label!r} but `filters` '
                                 f'has only {sorted(bands)}.')
            key, low, high = parse_band(bands[label], where, os.path.join(
                self.exo_folder, 'external', 'filters'))
            band = (os.path.basename(key[0]) if isinstance(key[0], str)
                    else f'{low:g}-{high:g} nm')
            idx = filters.add(('external', key) + ((exposure,) if exposure else ()), low, high,
                              f"External {label + ' ' if label else ''}({band}{f', {exposure * 1440:g} min exposures' if exposure else ''})", self, exposure)
            mask = np.ones(len(data['time']), bool) if label is None \
                else data['filter'] == value
            epochs = [None] if data['epoch'] is None else np.unique(data['epoch'][mask])
            for epoch in epochs:
                m = mask if epoch is None else mask & (data['epoch'] == epoch)
                groups.append((idx, label, epoch, {k: data[k][m] for k in ('time', 'flux', 'error')}))
        return groups

    def _write(self, entry, label, epoch, arrays, folder):
        '''
        Write one curve to `folder` as a csv of Time, Flux, Flux_err and return
        its path. `entry` is the checked entry, `label` its filter value (or
        None), `epoch` the file's epoch number (or None) and `arrays` the dict
        of time, flux and error arrays. Records the curve's facts for
        curve_info().
        '''
        stem = '_'.join(str(x) for x in (entry['name'], label, epoch) if x is not None)
        path = os.path.join(folder, re.sub(r'[^A-Za-z0-9_.-]+', '_', stem) + '.csv')
        owner = self._written.setdefault(path, (label, epoch))
        if owner != (label, epoch):                 # '1 b' and '1_b' make one file name: the second would overwrite the first
            raise ValueError(f"{entry['_where']}: the filter values {owner[0]!r} and {label!r} (epochs {owner[1]} and {epoch}) "
                             f'would both be written to {os.path.basename(path)}; rename one in the file.')
        DataFrame({'Time': arrays['time'], 'Flux': arrays['flux'],
                   'Flux_err': arrays['error']}).to_csv(path, index=False)
        info = {'source_epoch': None if epoch is None else int(epoch)}
        if entry.get('detrended'):
            info['detrending'] = 'off'
        self._info[path] = info
        return path

    def _curves(self, filters, presplit):
        '''
        Write the curves of every entry and yield (filter index, csv path).

        `filters` is the run's FilterSet. `presplit` is True for the curves of
        files with an epoch column, which are used as they are, and False for
        those still to be cut into epochs.
        '''
        seen = []
        for entry in self.entries:
            base = os.path.join(self.exo_folder, 'external', entry['name'])
            for idx, label, epoch, arrays in self._groups(entry, filters):
                if (epoch is not None) != presplit:
                    continue
                # a file to be cut writes split_curve_<n>.csv beside itself, so
                # each needs a folder of its own
                folder = base if presplit else os.path.join(base, str(label))
                os.makedirs(folder, exist_ok=True)
                path = self._write(entry, label, epoch, arrays, folder)
                seen.append(dict(name=entry['name'], label=label, epoch=epoch, points=len(arrays['time']),
                                 scatter=scatter(path)))
                yield idx, path
        for line in external_summary(seen):
            say(line)

    def fetch(self, filters):
        '''
        Yield (filter index, csv path) for the files without an epoch column,
        which the run cuts into epochs. `filters` is the run's FilterSet.
        '''
        yield from self._curves(filters, presplit=False)

    def presplit(self, filters):
        '''
        Yield (filter index, csv path) for each curve of a file that has an epoch
        column; they are used as they are. `filters` is the run's FilterSet.
        '''
        yield from self._curves(filters, presplit=True)
