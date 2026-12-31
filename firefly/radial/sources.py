"""
Where the public radial velocities come from (ADR 0067), and how sets of them are cleaned and chosen.

Each source is a class with `find(star)`, which returns the VelocitySets of that star and raises if the source cannot be used; `find_all` turns that into a line and goes on.
A new source needs that one method and its place in SOURCES. What is downloaded stays in firefly_runs/data/velocities, outside any run.
"""
import os
import re
import time
import zipfile
from dataclasses import dataclass, replace
from urllib.parse import urlencode

import numpy as np
import pandas as pd

from ..prior import archive
from ..console import say, waiting
from ..missions.targets import plain
from ..utils.paths import DATA_DIR
from ..utils.text import plural

FILLER = 1e6                    # m/s: no star moves this fast; the RVBank writes 1e8 for a velocity it does not have
SAME_TIME = 0.01                # d: two versions of one observation differ by up to 8.3 minutes of light travel
SHARED = 0.5                    # share of the smaller set's times found in another from which the two hold the same observations
HARPS_FIBRES = 2457167.         # BJD: new fibres at the end of May 2015 (Trifonov et al. 2020, Section 4.3; no velocity between 2457163.9 and 2457170.5)
HIRES_CCD = 2453236.5           # 19 August 2004, from the headers of NASA's files
J2000 = 51544.5                 # MJD


@dataclass
class VelocitySet:
    '''
    The velocities of one instrument from one place: `t` (BJD, or as `frame` says: 'BJD', 'HJD' or 'JD'), `v` and `s` (m/s, the error), the `instrument` as it is named there, the `reference` to cite and the `source`.
    '''
    source: str
    instrument: str
    reference: str
    t: np.ndarray
    v: np.ndarray
    s: np.ndarray
    frame: str = 'BJD'

    def __len__(self):
        return len(self.t)

    @property
    def family(self):
        '''The spectrograph, however the source writes it: sets of one family can hold the same observations.'''
        text = re.sub(r'[\s_-]', '', self.instrument).lower()
        for key, name in (('harpsn', 'HARPS-N'), ('harps', 'HARPS'), ('hires', 'HIRES'), ('hamilton', 'Hamilton'), ('sophie', 'SOPHIE'), ('elodie', 'ELODIE'), ('coralie', 'CORALIE'),
                          ('2dcoude', '2dCS'), ('ucles', 'UCLES')):
            if key in text:
                return name
        return self.instrument

    def where(self, rows):
        '''The same set with only `rows` (a boolean array or indices).'''
        return replace(self, t=self.t[rows], v=self.v[rows], s=self.s[rows])

    def describe(self):
        '''"HARPS (52 velocities, HARPS RVBank ...)".'''
        return f'{self.instrument} ({len(self)} velocities, {self.source}: {self.reference})'


def julian_days(t, frame):
    '''
    Times as full Julian dates: those that count from 2440000 (in some of NASA's files, whose headers only say "JD") and MJD are recognised by their size, a frame of 'MJD' being asked for the latter.
    Raises ValueError for anything else: a guess would put the orbit at a wrong phase.
    '''
    t = np.asarray(t, float)
    low, high = np.nanmin(t), np.nanmax(t)
    if 2.3e6 < low and high < 2.5e6:
        return t
    if frame == 'MJD' and 4e4 < low and high < 8e4:
        return t + 2400000.5
    if frame != 'MJD' and 5e3 < low and 1e4 < high < 3e4:       # a count from 2450000 would reach 10000 only in 2023, after these files were made
        return t + 2440000
    raise ValueError(f'times from {low:.6g} to {high:.6g} ({frame}) are not Julian dates that can be recognised')


def clean(one):
    '''The set in full Julian dates, in order of time, without fillers, missing values, errors that are not positive and repeated rows. Returns (set, how many rows were left out).'''
    ok = np.isfinite(one.t) & np.isfinite(one.v) & np.isfinite(one.s) & (one.s > 0) & (np.abs(one.v) < FILLER)
    kept = one.where(ok)
    if len(kept):
        kept.t = julian_days(kept.t, kept.frame)
        kept.frame = 'JD' if kept.frame == 'MJD' else kept.frame
        kept = kept.where(np.unique(np.round(kept.t, 6), return_index=True)[1])
    return kept, len(one) - len(kept)


def shared(a, b):
    '''The share of the smaller one of two arrays of times that the other has too, within SAME_TIME.'''
    small, large = sorted((a, b), key=len)
    if not len(small):
        return 0.
    return float(np.mean([np.abs(large - t).min() < SAME_TIME for t in small]))


def choose(sets):
    '''
    One set for each spectrograph, the largest, and no observation twice. Sets of one spectrograph from one source and reference (its files before and after an upgrade) count as one. Returns (the sets kept,
    a list of (set, why it was left out)).
    '''
    groups, kept, left = {}, [], []
    for one in sorted(sets, key=len, reverse=True):
        group = groups.setdefault((one.family, one.source, one.reference), [])
        if any(shared(one.t, other.t) >= SHARED for other in group):         # one paper's velocities from two pipelines
            left.append((one, f'the same observations as another file of {one.reference}'))
        else:
            group.append(one)
    size = lambda group: sum(len(one) for one in group)
    for (family, *_), group in sorted(groups.items(), key=lambda item: -size(item[1])):      # sorted is stable: of two equal ones the first found stays
        times = np.concatenate([one.t for one in group])
        for other in kept:
            theirs = np.concatenate([one.t for one in other])
            if other[0].family == family:
                left += [(one, f'{family} is taken from {other[0].reference}, which has more') for one in group]
                break
            if shared(times, theirs) >= SHARED:
                left += [(one, f'the same observations as {other[0].instrument} from {other[0].reference}') for one in group]
                break
        else:
            kept.append(group)
    return [one for group in kept for one in group], left


def split_upgrades(sets):
    '''HARPS and HIRES cut at the dates they became another instrument, whose velocities have their own zero point.'''
    out = []
    for one in sets:
        date = {'HARPS': HARPS_FIBRES, 'HIRES': HIRES_CCD}.get(one.family)
        if date is None:
            out.append(one)
            continue
        for part, word in ((one.t < date, 'before'), (one.t >= date, 'after')):
            if part.any():
                when = 'June 2015' if one.family == 'HARPS' else 'August 2004'
                out.append(replace(one.where(part), instrument=f'{one.family} {word} {when}'))
    return out


def targets_of(star, table):
    '''
    Which rows of a catalogue's targets (target_name, s_ra, s_dec, t_min) are `star`: those that `Star.owns` finds, less the other stars of a binary. HIRES has 55 Cnc B at the position of 55 Cnc: a name that ends in a
    capital B, C or D after a digit is another star, unless the host's name ends so too.
    '''
    letter = table['target_name'].astype(str).str.extract(r'\d\s*([BCD])$')[0]
    return star.owns(table) & (letter.isna() | (letter == star.name[-1:])).to_numpy()


def _cached(name, url, timeout=120, days=np.inf):
    '''The path of the download `name` in the cache, fetched from `url` if it is not there or older than `days`. A download that breaks off leaves nothing.'''
    path = os.path.join('firefly_runs', 'data', 'velocities', name)
    if not os.path.exists(path) or time.time() - os.path.getmtime(path) > days * 86400:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        content = archive._download(url, timeout, 60)
        with open(f'{path}.tmp', 'wb') as f:
            f.write(content)
        os.replace(f'{path}.tmp', path)
    return path


class RVBank:
    '''The HARPS RVBank, version 2: every public HARPS velocity to January 2022 in one file of 45 MB (CC0). The velocities of the instrument's own pipeline, corrected for the nights' zero points.'''
    name = 'HARPS RVBank'
    reference = 'Trifonov et al. 2020, A&A 636, A74'
    file = 'HARPS_RVBank_ver02.csv.zip'
    url = 'https://raw.githubusercontent.com/3fon3fonov/HARPS_RVBank/master/' + file

    def find(self, star):
        path = _cached(self.file, self.url, timeout=900)
        try:
            with zipfile.ZipFile(path) as z, z.open(z.namelist()[0]) as f:
                return self.read(f, star)
        except zipfile.BadZipFile:
            os.remove(path)             # an error page, or half a file: the next run asks again
            raise

    def read(self, file, star):
        '''The set of `star` in the open csv `file`.'''
        table = pd.read_csv(file, usecols=['target', 'ra', 'dec', 'BJD', 'RV_drs_nzp', 'e_RV_drs_nzp'], low_memory=False)
        targets = table.groupby('target', sort=False)[['ra', 'dec', 'BJD']].first().reset_index()
        targets = targets.rename(columns={'target': 'target_name', 'ra': 's_ra', 'dec': 's_dec'}).assign(t_min=targets['BJD'] - 2400000.5)
        rows = table[table['target'].isin(targets['target_name'][targets_of(star, targets)])]
        if not len(rows):
            return []
        return [VelocitySet(self.name, 'HARPS', self.reference, *(rows[c].to_numpy(float) for c in ('BJD', 'RV_drs_nzp', 'e_RV_drs_nzp')))]


def read_vizier(text):
    '''The tables of a VizieR tab-separated answer, as DataFrames of text.'''
    tables, block = [], []
    for line in text.splitlines() + ['']:
        if line.startswith('#'):
            continue
        if line.strip():
            block.append(line.split('\t'))
        elif block:
            if len(block) > 3 and set(''.join(block[2])) <= {'-', ' '}:         # names, units, a rule, the rows
                tables.append(pd.DataFrame([[x.strip() for x in row] for row in block[3:] if len(row) == len(block[0])], columns=block[0]))
            block = []
    return tables


class Hires:
    '''HIRES velocities to 2014 of 1,699 stars (Butler et al. 2017), from VizieR.'''
    name = 'HIRES'
    reference = 'Butler et al. 2017, AJ 153, 208'
    # the main server answered 404 on 2026-12-22 and its mirror did not
    hosts = ('https://vizier.cds.unistra.fr', 'https://vizier.cfa.harvard.edu')

    def table(self, name, columns, **query):
        '''One table of the catalogue as a DataFrame with at least `columns`, from the cache or the first host that has it.'''
        error = None
        for host in self.hosts:
            url = f'{host}/viz-bin/asu-tsv?' + urlencode({**query, '-out.max': 'unlimited'})
            try:
                path = _cached(name, url)
            except Exception as e:
                error = e
                continue
            with open(path, encoding='utf-8', errors='replace') as f:
                tables = [t for t in read_vizier(f.read()) if set(columns) <= set(t.columns) and len(t)]
            if tables:
                return tables[0]
            os.remove(path)
            error = ValueError(f'{host} did not send the table')
        raise error

    def find(self, star):
        targets = self.table('hires_targets.tsv', ['Name', '_RA', '_DE'], **{'-source': 'J/AJ/153/208/targets'})
        place = pd.DataFrame(dict(target_name=targets['Name'], s_ra=pd.to_numeric(targets['_RA'], errors='coerce'), s_dec=pd.to_numeric(targets['_DE'], errors='coerce'), t_min=J2000))
        out = []
        for name in targets['Name'][targets_of(star, place)]:
            rows = self.table(f'hires_{plain(name)}.tsv', ['BJD', 'RV', 'e_RV'], **{'-source': 'J/AJ/153/208/table1', 'Name': name})
            out.append(VelocitySet(self.name, 'HIRES', self.reference, *(pd.to_numeric(rows[c], errors='coerce').to_numpy(float) for c in ('BJD', 'RV', 'e_RV'))))
        return out


def read_nasa(text):
    '''(header, rows) of one of NASA's velocity files: a dict and an array of time, velocity and error. Raises ValueError if the velocities are not in m/s.'''
    header, rows = {}, []
    for line in text.splitlines():
        if line.startswith('\\'):
            key, _, value = line[1:].partition('=')
            header[key.strip()] = value.strip().strip('"\'').strip()
        elif line.strip() and line[0] != '|':
            rows.append([float(x) if re.fullmatch(r'[-+.\deE]+', x) else np.nan for x in line.split()[:3]])
    if header.get('VALUE_UNITS') != 'm/s':
        raise ValueError(f"velocities in {header.get('VALUE_UNITS')}, not m/s")
    return header, np.array([row for row in rows if len(row) == 3], float).reshape(-1, 3)


class NasaFiles:
    '''
    The radial-velocity files of the NASA Exoplanet Archive: one for each star, paper and instrument, from the literature. They are not in its query service and the star's name is only inside each, so
    an index made from the archive's own bulk list ships with Firefly (validation/velocities/nasa_index.py).
    '''
    name = 'NASA Exoplanet Archive'
    index = os.path.join(DATA_DIR, 'Search', 'nasa_velocities.csv')
    url = 'https://exoplanetarchive.ipac.caltech.edu/data/ExoData/{}/{}/data/{}'

    def find(self, star):
        table = pd.read_csv(self.index, dtype=str, keep_default_na=False)
        rows = table[(table['star'].map(plain) == plain(star.name)) | (table['host'].map(plain) == plain(star.name))]
        return [one for file in rows['file'] if (one := self.read(file)) is not None]

    def read(self, file):
        '''The set in `file`, or None, with a line, if it cannot be read.'''
        number = file.split('_')[1]
        path = _cached(os.path.join('nasa', file), self.url.format(number[:4], number, file))
        try:
            with open(path, encoding='utf-8', errors='replace') as f:
                header, rows = read_nasa(f.read())
        except ValueError as e:
            say(f'Skipping {file} of the {self.name}: {e}.')
            return None
        frame = header.get('TIME_REFERENCE_FRAME', '').upper()
        frame = next((f for f in ('BJD', 'HJD', 'MJD') if frame.startswith(f)), 'JD')
        return VelocitySet(self.name, re.sub(r'^[a-z]: ', '', header.get('INSTRUMENT', 'unknown')), header.get('REFERENCE', file), *rows.T, frame=frame)


SOURCES = [RVBank, Hires, NasaFiles]


def find_all(star, sources=None):
    '''
    The cleaned sets of `star` from every source that answers. A source that fails, and a set whose times cannot be recognised, is a printed line. Returns (sets, how many rows were left out, the names of
    the sources that failed).
    '''
    sets, dropped, failed = [], 0, []
    for source in (SOURCES if sources is None else sources):
        source = source()
        try:
            with waiting(f'Looking for velocities: {source.name}'):
                found = source.find(star)
        except Exception as e:
            say(f'Unable to use {source.name} ({type(e).__name__}: {e}). Continuing without it.')
            failed.append(source.name)
            continue
        for one in found:
            try:
                one, n = clean(one)
            except ValueError as e:
                say(f'Left out {one.describe()}: {e}.')
                continue
            dropped += n
            if len(one):
                sets.append(one)
    if dropped:
        say(f'Left out {plural(dropped, "row")} without a new velocity (placeholders, missing values and repeats).')
    return sets, dropped, failed
