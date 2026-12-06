"""
The single-epoch light curves of one run, each tagged with its filter.
"""
import random
from math import ceil

from natsort import natsorted
from pandas import DataFrame, read_csv
from transitfit import split_lightcurve_file


def normalise(path):
    '''
    Divide a split curve by its median flux, in place, so that TESS (e-/s) and
    JWST share a scale and one set of detrending limits. Done here rather than
    with TransitFit's median_normalisation, which crashed in 3.4.1 on the sparse
    (telescope, filter, epoch) array that several filters produce.

    `path` is the csv of one split curve (columns Flux and Flux_err are both
    divided). The file is overwritten; nothing is returned.
    '''
    d = read_csv(path)
    med = d['Flux'].median()
    d['Flux'] = d['Flux'] / med
    d['Flux_err'] = d['Flux_err'] / med
    d.to_csv(path, index=False)


class CurveSet:

    '''
    The split light curves of a run as (path, filter index) pairs, with the
    ephemeris and window used to split them.
    '''
    def __init__(self, t0, P, t14, cutoff, window, seed=None):
        '''
        t0 and P in days, t14 in minutes; cutoff and window are passed to
        TransitFit's split_lightcurve_file. A `seed` (int) gives the sampling
        its own random generator, so the choice of curves repeats whatever else
        draws from Python's `random`; None uses the shared one.
        '''
        self.rng = random if seed is None else random.Random(int(seed))
        self.t0, self.P, self.t14 = t0, P, t14
        self.cutoff, self.window = cutoff, window
        self.curves = []    # (split csv path, filter index)
        self.meta = {}      # path -> dict(detrending, source_epoch)

    def __len__(self):
        '''Number of curves.'''
        return len(self.curves)

    @property
    def paths(self):
        '''The csv path of every curve.'''
        return [path for path, _ in self.curves]

    def split(self, csv, filter_idx=0, normalised=False, **info):
        '''
        Cut a light curve into single epochs and add them.

        `csv` is the file to cut and `filter_idx` its TransitFit filter. With
        `normalised` each epoch is divided by its median flux. `info` (detrending,
        source_epoch) is recorded for every epoch, as in add(). The epochs are
        written beside `csv` as split_curve_<n>.csv, so each file to cut needs
        its own folder. Returns nothing.
        '''
        out = split_lightcurve_file(csv, t0=self.t0, P=self.P, t14=self.t14,
                                    cutoff=self.cutoff, window=self.window)
        out = [s + '.csv' for s in out]
        for path in out:
            self.add(path, filter_idx, normalised, **info)

    def add(self, path, filter_idx, normalised=False, detrending=0,
            source_epoch=None):
        '''
        Add one curve that is already a single epoch.

        `path` is its csv (Time, Flux, Flux_err) and `filter_idx` its TransitFit
        filter. With `normalised` it is divided by its median flux. `detrending`
        (the index of the model in TransitFit's detrending list) goes into the
        data file, and `source_epoch` is the epoch number the data came with,
        kept for later timing work. Returns nothing.
        '''
        if normalised:
            normalise(path)
        self.curves.append((path, filter_idx))
        self.meta[path] = dict(detrending=detrending, source_epoch=source_epoch)

    def sample(self, curve_sample):
        '''
        Keep a random fraction of all curves, pooled over filters.

        `curve_sample` is the fraction, 0 < curve_sample <= 1; ceil(fraction x
        number of curves) are kept, in natural path order. Replaces
        self.curves and returns nothing.
        '''
        k = int(ceil(curve_sample * len(self.curves)))
        self.curves = natsorted(self.rng.sample(self.curves, k=k),
                                key=lambda c: c[0])

    def sample_each_filter(self, curve_sample):
        '''
        Keep a random fraction of each filter's curves, and at least one, so a
        curve_sample below 1 can never drop a whole filter (e.g. the lone JWST
        curve) from the fit.
        '''
        sampled = []
        for f in sorted({f for _, f in self.curves}):
            group = [c for c in self.curves if c[1] == f]
            k = max(1, ceil(curve_sample * len(group)))
            sampled += self.rng.sample(group, k=k)
        self.curves = natsorted(sampled, key=lambda c: c[0])

    def curves_per_filter(self):
        '''
        How many curves each filter has, as a dict of filter index to count,
        for the filters that have any. Returns a dict. Every curve has an epoch
        index of its own, so this is also the number of epochs TransitFit counts
        in each filter when it chooses a fitting mode.
        '''
        counts = {}
        for _, f in self.curves:
            counts[f] = counts.get(f, 0) + 1
        return counts

    def compact_filters(self, rows, *per_filter):
        '''
        Renumber the filters that have curves from 0, as TransitFit needs every
        index up to the largest to have data. Returns the rows kept, followed by
        each of the other per-filter lists cut down to match.
        '''
        used = sorted({f for _, f in self.curves})
        remap = {old: new for new, old in enumerate(used)}
        self.curves = [(path, remap[f]) for path, f in self.curves]
        rows = [[remap[r[0]], r[1], r[2]] for r in rows if r[0] in remap]
        return (rows, *([values[old] for old in used] for values in per_filter))

    def write_data_paths(self, path):
        '''
        TransitFit's data file: one epoch per curve, one telescope.

        `path` is the csv to write, with columns Path, Telescope (always 0, as
        it is only a label), Filter, Epochs (0 to n-1) and Detrending (from add(),
        0 for curves added without one). Returns nothing.
        '''
        meta = [self.meta.get(p, {}) for p in self.paths]
        DataFrame({'Path': self.paths,
                   'Telescope': 0,
                   'Filter': [f for _, f in self.curves],
                   'Epochs': range(len(self.curves)),
                   'Detrending': [m.get('detrending', 0) for m in meta]}
                  ).to_csv(path, index=False)
