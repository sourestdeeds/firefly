"""
What the reductions of different missions share (ADR 0032).

Some data have to be reduced by software before they can be fitted: WFC3 spatial scans by Iraclis. Others may follow
(CHEOPS imagette photometry, K2 pixel files). Each reduction is slow, downloads a lot and gives the same answer when
repeated, so the same three things apply to all of them: the raw data and the reduced curves are kept in a cache outside
any run folder (the run folder is zipped and may be deleted), the cache is keyed by the version of the reducing software
(a new version never reuses an old reduction), and a unit that is already reduced is skipped. This module is those
three things. A subclass says how to find the units (visits, quarters), how to download one and how to reduce one.
"""
import os
from abc import ABC, abstractmethod


class Reduction(ABC):
    '''
    The reduction of one planet's data by one piece of software, cached. To add one, subclass this:

    1. set `kind`, the folder under firefly_runs/data (for example 'hst'), and `tool`, the software's name;
    2. write `tool_version` (a classmethod, so that the cache folder can be named without a run), `find`, `fetch`
       and `reduce`, and override `unit_name` if a unit has no 'name' key;
    3. a unit is reduced when `<unit name>.csv` is in the cache folder; override `is_reduced` if it is not.
    '''

    kind = None     # the folder under firefly_runs/data
    tool = None     # the reducing software; with its version it names the cache folder

    def __init__(self, exoplanet, archive='nasa', units=None):
        '''
        `exoplanet` is the planet name, `archive` the archive whose ephemeris chooses the units and `units` a list of
        unit names to use instead of choosing.
        '''
        self.exoplanet, self.archive, self.units = exoplanet, archive, units

    @classmethod
    @abstractmethod
    def tool_version(cls):
        '''The installed version of the reducing software, as text. Raises ImportError, saying how to install it, if none.'''

    @classmethod
    def cache_folder(cls, name):
        '''
        Where a planet's downloads and reductions are kept: firefly_runs/data/<kind>/<planet>/<tool>-<version>, under the
        working directory like the archive tables. Another version gets its own folder. Returns an absolute path.
        '''
        return os.path.abspath(os.path.join('firefly_runs', 'data', cls.kind, name.replace(' ', '_'),
                                            f'{cls.tool}-{cls.tool_version()}'))

    @abstractmethod
    def find(self):
        '''Returns (the archive's name for the planet, the list of units to reduce, each a dict), choosing them or taking `self.units`.'''

    def unit_name(self, unit):
        '''The name of a unit (a dict from find), which names its files. Returns a str.'''
        return unit['name']

    def empty_message(self, name):
        '''The error for a planet with nothing to reduce, `name` being the archive's name for it.'''
        return f'No {self.kind} data of {name} can be reduced.'

    def is_reduced(self, workdir, unit):
        '''Whether the unit is already reduced in `workdir`: its csv is there.'''
        return os.path.exists(os.path.join(workdir, f'{self.unit_name(unit)}.csv'))

    @abstractmethod
    def fetch(self, workdir, unit):
        '''Download the unit's raw data into `workdir` if it is not there, and check that it is whole. Raises ValueError if not.'''

    @abstractmethod
    def reduce(self, workdir, unit):
        '''Reduce the unit, leaving its csv (and whatever else the mission reads) in `workdir`. Raises ValueError on failure.'''

    def run(self, folder=None):
        '''
        Find the units and download and reduce each that is not reduced already.

        `folder` is the cache (default `cache_folder`). Returns (name, folder, unit names, units). Raises ValueError if
        there is nothing to reduce; nothing is downloaded then.
        '''
        from rich import print
        name, units = self.find()
        if not units:
            raise ValueError(self.empty_message(name))
        workdir = os.path.abspath(folder or self.cache_folder(name))
        os.makedirs(workdir, exist_ok=True)
        for unit in units:
            if self.is_reduced(workdir, unit):
                print(f'{self.unit_name(unit)}: already reduced')
                continue
            self.fetch(workdir, unit)
            self.reduce(workdir, unit)
        return name, workdir, [self.unit_name(u) for u in units], units
