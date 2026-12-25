"""
The single-epoch light curves of one run, each tagged with its filter.
"""
import contextlib
import io
import random
import re
from math import ceil
from statistics import median

from natsort import natsorted
from pandas import DataFrame, read_csv
from .transitfit import split_lightcurve_file

from .utils.text import ranges


def normalise(path):
    '''
    Divide a split curve by its median flux, in place, so that TESS (e-/s) and
    JWST share a scale and one set of detrending limits. Done here rather than
    with TransitFit's median_normalisation, which crashed in 3.4.1 on the sparse
    (telescope, filter, epoch) array that several filters produce.

    `path` is the csv of one split curve (columns Flux and Flux_err are both
    divided). The file is overwritten. Returns the median it was divided by.
    '''
    d = read_csv(path)
    med = d['Flux'].median()
    d['Flux'] = d['Flux'] / med
    d['Flux_err'] = d['Flux_err'] / med
    d.to_csv(path, index=False)
    return float(med)


# The window around each transit is capped at this fraction of the period either side (ADR 0037), but never below
# WINDOW_FLOOR transit durations either side, so that a long transit keeps a baseline
WINDOW_PHASE = 0.15
WINDOW_FLOOR = 1.5


def capped_window(window, P, t14, phase=WINDOW_PHASE):
    '''
    The window to give TransitFit's splitter, which keeps data within t0 +- 0.5 t14 window: `window` itself, or less when that
    reaches further than max(phase * P, WINDOW_FLOOR * t14) from the transit.

    A window of 12 is six transit durations each side, which for a short period is the whole orbit: the curve then holds the
    secondary eclipse and the phase curve, which a per-epoch quadratic cannot follow (WASP-18 b's Rp/R* came out 1.8% high,
    ADR 0037). `P` is in days, `t14` in minutes. `phase` None, a window that is None, or a t14 that is not a positive number
    leave `window` as it was. Returns a float or the `window` given.
    '''
    if phase is None or window is None or not (t14 and t14 > 0) or not P:
        return window
    reach = max(phase * P * 1440.0, WINDOW_FLOOR * t14)         # minutes each side
    return min(window, 2.0 * reach / t14)


class CurveSet:

    '''
    The split light curves of a run as (path, filter index) pairs, with the
    ephemeris and window used to split them.
    '''
    def __init__(self, t0, P, t14, cutoff, window, seed=None, window_phase=None):
        '''
        t0 and P in days, t14 in minutes; cutoff and window are passed to
        TransitFit's split_lightcurve_file, the window first capped at `window_phase` of the
        period either side (capped_window; None, the default here, leaves it as given). A `seed` (int) gives the sampling
        its own random generator, so the choice of curves repeats whatever else
        draws from Python's `random`; None uses the shared one.
        '''
        self.rng = random if seed is None else random.Random(int(seed))
        self.t0, self.P, self.t14 = t0, P, t14
        self.cutoff, self.window_asked = cutoff, window
        self.window = capped_window(window, P, t14, window_phase)
        self.curves = []
        self.cuts = []          # (label, kept, discarded epochs) per file cut, for cut_summary()    # (split csv path, filter index)
        self.meta = {}      # path -> dict(detrending, source_epoch, timed, level: the median flux it was divided by, or None)

    def __len__(self):
        '''Number of curves.'''
        return len(self.curves)

    @property
    def paths(self):
        '''The csv path of every curve.'''
        return [path for path, _ in self.curves]

    def split(self, csv, filter_idx=0, normalised=False, label=None, **info):
        '''
        Cut a light curve into single epochs and add them.

        `csv` is the file to cut and `filter_idx` its TransitFit filter. With
        `normalised` each epoch is divided by its median flux. `info` (detrending,
        source_epoch) is recorded for every epoch, as in add(). The epochs are
        written beside `csv` as split_curve_<n>.csv, so each file to cut needs
        its own folder. `label` names the file in cut_summary() (a sector, say). Returns nothing.
        '''
        # TransitFit prints one "Light curve N discarded" line per epoch with no transit in it: collect
        # them, and say once what was cut, how many were kept and why the others were not
        caught = io.StringIO()
        with contextlib.redirect_stdout(caught):
            out = split_lightcurve_file(csv, t0=self.t0, P=self.P, t14=self.t14,
                                        cutoff=self.cutoff, window=self.window)
        out = [s + '.csv' for s in out]
        discarded = [int(n) for n in re.findall(r'Light curve (\d+) discarded', caught.getvalue())]
        other = re.sub(r'Light curve \d+ discarded\n?', '', caught.getvalue()).strip()
        if other:
            print(other)
        self.cuts.append((label, len(out), discarded))
        for path in out:
            self.add(path, filter_idx, normalised, **info)

    def window_note(self):
        '''One line saying the window was capped and by how much (ADR 0037), or '' when it was not.'''
        if self.window == self.window_asked:
            return ''
        half = 0.5 * self.t14 * self.window / 60
        return (f'Window: {half:.1f} h ({half / (self.P * 24):.2f} of the orbit) is kept on either side of each transit, rather than {0.5 * self.t14 * self.window_asked / 60:.1f} h, '
                'so that the secondary eclipse and phase curve are not included.')

    def cut_summary(self):
        '''
        One line for everything split() has cut so far: the epochs kept and discarded, and which file lost which
        epochs. '' when no epoch was discarded (the old output said nothing then either).
        '''
        lost = [(label, epochs) for label, _, epochs in self.cuts if epochs]
        if not lost:
            return ''
        kept = sum(k for _, k, _ in self.cuts)
        dropped = sum(len(e) for _, e in lost)
        named = [f'{label}: epochs {ranges(e)}' if label else f'epochs {ranges(e)}' for label, e in lost]
        files = f' from {len(self.cuts)} files' if len(self.cuts) > 1 else ''
        return (f'Cut {kept + dropped} epochs{files}: kept {kept}, discarded {dropped} with no data within '
                f"{self.cutoff:g} x T14 of a predicted transit ({'; '.join(named)}).")

    def add(self, path, filter_idx, normalised=False, detrending=0,
            source_epoch=None, timed=True):
        '''
        Add one curve that is already a single epoch.

        `path` is its csv (Time, Flux, Flux_err) and `filter_idx` its TransitFit
        filter. With `normalised` it is divided by its median flux. `detrending`
        (the index of the model in TransitFit's detrending list) goes into the
        data file, and `source_epoch` is the epoch number the data came with,
        kept for later timing work; `timed` False keeps the curve out of the data ephemeris. Returns nothing.
        '''
        level = normalise(path) if normalised else None
        self.curves.append((path, filter_idx))
        self.meta[path] = dict(detrending=detrending, source_epoch=source_epoch, timed=timed, level=level)

    def median_level(self, filter_idx=None):
        '''
        The star's flux: the median, over the curves that are kept (of one filter, if `filter_idx` is given), of the median flux each was divided by.
        NaN if none was normalised.
        '''
        levels = [m['level'] for path, f in self.curves if filter_idx in (None, f) and (m := self.meta.get(path, {})).get('level')]
        return median(levels) if levels else float('nan')

    def half_length(self, filter_idx):
        '''How far a curve of this filter reaches from its transit, in days: the median, over the filter's curves that are kept, of the furthest point's distance from the predicted mid-time.'''
        reach = []
        for path, f in self.curves:
            if f == filter_idx:
                t = read_csv(path)['Time']
                middle = (t.min() + t.max()) / 2                    # as TransitFit's detrending chooses the transit of a curve
                reach.append(float((t - self.t0 - round((middle - self.t0) / self.P) * self.P).abs().max()))
        return median(reach)

    def by_filter(self, labels):
        '''
        [(label, number of curves, number of points)] for every filter that has curves, in filter order.
        `labels` are the filter names, indexed by the curves' filter index.
        '''
        rows = []
        for f in sorted({f for _, f in self.curves}):
            paths = [p for p, g in self.curves if g == f]
            points = 0
            for p in paths:
                with open(p) as handle:
                    points += max(sum(1 for _ in handle) - 1, 0)
            rows.append((str(labels[f]), len(paths), points))
        return rows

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
