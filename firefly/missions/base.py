"""
What a telescope has to provide.

A mission downloads one planet's light curves and says which TransitFit filter
each belongs to. To add a telescope, subclass Mission and register it in
firefly.missions.MISSIONS.
"""
from abc import ABC, abstractmethod

import numpy as np
from pandas import read_csv

from ..config import TREND_SHARE


def scatter(csv):
    '''
    Point-to-point scatter of a Time, Flux, Flux err csv as a fraction of its
    median flux: the standard deviation of successive differences divided by
    sqrt(2). `csv` is the path; returns a float.
    '''
    flux = read_csv(csv)['Flux'].values
    return float(np.std(np.diff(flux)) / np.sqrt(2) / np.median(flux))


class FilterSet:
    '''
    The TransitFit filters of one run, shared between missions. Each distinct
    instrument mode gets the next index.
    '''

    def __init__(self):
        '''Start with no filters.'''
        self.rows = []      # [index, low wavelength (or filter file), high]
        self.labels = []    # human readable name per index
        self.owners = []    # the Mission that registered each index
        self.exposures = []     # the exposure (days) of the curves of each index where a mission's filters have their own, else None
        self._index = {}

    def add(self, key, low, high, label, owner, exposure=None):
        '''
        Index of the filter for `key`, registering it the first time.

        `low` and `high` are the boxcar wavelength limits (nm) or, for a
        filter file, the file path and ''; `label` is a readable name and
        `owner` the Mission registering it. `exposure` (days) is for a mission whose
        filters do not share one (`Mission.exposure`). They are only stored the first
        time `key` is seen. Returns the integer filter index.
        '''
        if key not in self._index:
            self._index[key] = len(self.rows)
            self.rows.append([len(self.rows), low, high])
            self.labels.append(label)
            self.owners.append(owner)
            self.exposures.append(exposure)
        return self._index[key]


class Mission(ABC):
    '''
    One telescope's data for one planet. To add a telescope, subclass this:

    1. set `name`, the value users pass as firefly(mission=...);
    2. write `fetch`, yielding (filter index, csv path) for each light curve. The
       csv has columns Time (BJD), Flux and Flux err, and each filter is
       registered with FilterSet.add;
    3. override `from_config` if it needs run settings, and `density_cadence` if
       the median time step of the data is not the right cadence;
    4. add the class to firefly.missions.MISSIONS.

    Every choice of missions runs through Retrieval (ADR 0029).
    '''

    name = None     # as given in firefly(mission=...)
    # Whether this mission's curves may be timed for the data ephemeris (ADR 0015). False for curves whose
    # systematics (the HST ramps) move the mid-time, so that a curve is never timed by a string match on its model.
    timed = True

    # The exposure of one point in days, if it is long enough to smear the transit (Kepler and K2 long
    # cadence), set by the mission from its files; None means treat points as instants.
    # firefly/supersample.py integrates the model over it. All of a mission's curves share one filter
    # and so one exposure; a mission whose filters differ gives each its own in FilterSet.add (ADR 0062).
    exposure = None

    # The run's defaults that depend on which missions are fitted (ADR 0029, step 4; FitConfig.resolve reads them).
    # `alone_as_before`: when this is the only mission the earlier pipeline's settings hold (curves left in raw flux with wide
    # detrending limits, no jitter term per curve, no limb-darkening multiplier); only TESS has them, since that pipeline was TESS only.
    alone_as_before = False
    # The default of `ldtk_uncertainty_multiplier` the mission asks for; the largest of the fitted missions' is used
    # (the theoretical profiles of JWST and HST are not instrument specific, the TransitFit paper's reason for 10).
    ldtk_multiplier = 1.0

    # Whether the telescope can shift the flux suddenly, so that the residuals are searched for jumps (ADR 0077): a mirror segment of JWST that moves.
    jumps = False

    # Whether its curves are searched for points far from their neighbours (ADR 0080). TESS's hold so few that it gained nothing.
    outliers = False

    # The observations that were found but could not be downloaded, by name; `fetch` sets it if it goes on without them. The run warns of them.
    lost = ()

    def __init__(self, exoplanet, exo_folder):
        '''exo_folder is where downloads for this run belong.'''
        self.exoplanet = exoplanet
        self.exo_folder = exo_folder

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''
        Build the mission from a FitConfig. Override to take its settings.

        `exoplanet` is the planet name, `exo_folder` the run folder for
        downloads and `config` the FitConfig of the run. This base version
        ignores `config`.
        '''
        return cls(exoplanet, exo_folder)

    def density_cadence(self, files):
        '''
        Cadence in seconds for the density plot, from the fitted curves of one
        of this mission's filters: by default their median time step.

        `files` is a list of the fitted light curve csvs of that filter (each
        with a Time column in days). Returns a float in seconds.
        '''
        t = np.concatenate([read_csv(f)['Time'].values for f in files])
        return float(np.median(np.diff(np.sort(t)))) * 86400

    # Detrending models this mission needs beyond the run's list: a dict of
    # name -> (TransitFit model, limits of its coefficients). curve_info() names
    # the one a curve uses. Empty for TESS and JWST.
    extra_detrending = {}

    def curve_info(self, csv):
        '''
        Extra facts about one of this mission's curves, as keyword arguments for
        CurveSet.add and split: detrending (a key of `extra_detrending`, or
        absent for the run's own model) and source_epoch.
        `csv` is the path fetch() or presplit() gave. Returns a dict, empty here.
        '''
        return {}

    @staticmethod
    def trend_limit(half_length, level, order):
        '''
        The largest detrending coefficient a curve of this mission may have when `level_bound` is on, as a fraction of the flux per day (per day^n for
        the n-th term), never over 1 (ADR 0062). `half_length` is how far the curves reach from their transit in days, `level` the star's median flux
        and `order` the order of the polynomial: TransitFit takes one limit for all its terms, so it is the one that lets each of them change the flux by TREND_SHARE at the end of a curve.
        '''
        return min(1., TREND_SHARE * max(1 / half_length, 1 / half_length ** order))

    def settings(self):
        '''
        What this mission was told to do, as a JSON-able dict, for the run folder
        so that the zip records it, or None if there is nothing to record (TESS
        and JWST take their settings from the run's own). Returns None here.
        '''
        return None

    def presplit(self, filters):
        '''
        Yield (filter index, csv path) for curves that are already single epochs
        and must not be cut again. The files may be written, and filters
        registered, as in fetch(). Returns an iterator, empty here.
        '''
        return iter(())

    @abstractmethod
    def fetch(self, filters):
        '''
        Download the light curves, registering filters in the FilterSet, and
        yield (filter index, csv path) for each. A generator, so that each curve
        can be split as soon as it has arrived.
        '''


def archive_position(exoplanet, ra=None, dec=None):
    '''
    (ra, dec) in degrees of a planet's host: the values given, or the NASA archive's (loaded if needed).
    Raises KeyError, saying how to pass them, if the archive has no position for the planet.
    '''
    if ra is not None and dec is not None:
        return float(ra), float(dec)
    from ..prior import archive
    if archive.catalog.nasa is None:
        archive.catalog.load()
    rows = archive.catalog.nasa[archive.catalog.nasa['pl_name'] == exoplanet].dropna(subset=['ra', 'dec'])
    if not len(rows):
        raise KeyError(f'{exoplanet} has no position in the NASA archive; pass ra and dec.')
    return float(rows['ra'].iloc[-1]), float(rows['dec'].iloc[-1])
