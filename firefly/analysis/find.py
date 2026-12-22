"""
Look for the transit round its predicted time, in light curves that have not been cut yet (ADR 0060).

For a planet whose ephemeris is too old to say when the transit is, and too shallow to be timed curve by curve: the epochs are stacked at the known period, and the depth of the transit is
measured (`preflight`) at trial times either side of the prediction.
"""
import math
from dataclasses import dataclass

import numpy as np

from .ephemeris import transit_shape
from .preflight import DEPTH_SIGMA, MIN_SNR, contacts, curve_depth, mean_depth

TRIGGER = 0.25          # of the duration: a prediction less certain than this is looked for
SIGMAS = 3.0            # errors of the prediction searched either side
MOST = 0.45             # of the period: never further, or the next transit is in the range
STEP = 0.1              # of the duration, between trial times
HALF_WINDOW = 1.5       # durations either side of a trial time that are fitted
GAIN = 3.0              # by which the S/N must beat that at the predicted time


@dataclass
class Found:
    '''The best trial: `offset` from the prediction and its `error` in minutes, the S/N and depth there (`snr`, `depth`), the S/N at the prediction (`before`), the `reach` of the search in minutes and `accepted`.'''
    offset: float
    error: float
    snr: float
    depth: float
    before: float
    reach: float
    accepted: bool


def stacked(series, t0, P, t14, shape):
    '''(S/N, depth) of the transits of `series`, a list of (time, flux, error) arrays in time order, at `t0` + n `P`; (0, nan) if none is covered. `t14` in minutes.'''
    half, depths = HALF_WINDOW * t14 / 1440., []
    for time, flux, error in series:
        for n in range(math.ceil((time[0] - half - t0) / P), math.floor((time[-1] + half - t0) / P) + 1):
            centre = t0 + n * P
            i, j = np.searchsorted(time, (centre - half, centre + half))
            if j - i < 20:
                continue
            one = curve_depth(time[i:j], flux[i:j], error[i:j], centre, t14, shape)
            if one is not None:
                depths.append(one)
    if not depths:
        return 0., math.nan
    depth, error = mean_depth(depths)
    return depth / error, depth


def look(series, t0, P, uncertain, rp, a, inc, low=0., high=math.inf, reach=None):
    '''
    Search for the transit round the predicted times `t0` + n `P` (days). `series` is a list of (time, flux, error) arrays, one for each uncut light curve, `uncertain` the error of
    the prediction in minutes, `rp`, `a` and `inc` the archive's transit shape and `low` and `high` the depths the prior on Rp/R* can reach, over the shape's. `reach` (minutes) overrides
    how far is searched. Returns a Found, or None if the shape is no transit or the prediction is certain enough (TRIGGER).
    '''
    shape = transit_shape(P, rp, a, inc)
    t14 = contacts(shape)
    if not math.isfinite(t14) or not uncertain > TRIGGER * t14:
        return None
    clean = []
    for time, flux, error in series:
        time, flux, error = (np.asarray(v, float) for v in (time, flux, error))
        good = np.isfinite(time) & np.isfinite(flux) & np.isfinite(error)
        order = np.argsort(time[good], kind='stable')
        if good.any():
            clean.append(tuple(v[good][order] for v in (time, flux, error)))
    reach = min(SIGMAS * uncertain, MOST * P * 1440.) if reach is None else reach
    at = lambda minutes: stacked(clean, t0 + minutes / 1440., P, t14, shape)
    before = at(0.)[0]
    trials = np.arange(-math.floor(reach / (STEP * t14)), math.floor(reach / (STEP * t14)) + 1) * STEP * t14
    values = np.array([at(m)[0] for m in trials])
    best = trials[int(np.argmax(values))]
    fine = best + np.linspace(-1, 1, 11) * STEP * t14
    snr, depth = np.array([at(m) for m in fine]).T
    k = int(np.argmax(snr))
    # chi-squared falls by the square of the S/N: the offset's error is where that is 1 less than at the best, on the parabola through the trials
    wide = np.linspace(-0.3, 0.3, 7) * t14
    curve = np.polyfit(wide, [at(fine[k] + w)[0] ** 2 for w in wide], 2)[0]
    error = 1 / math.sqrt(-curve) if curve < 0 else t14 / 2
    within = low - DEPTH_SIGMA * abs(depth[k] / max(snr[k], 1e-9)) <= depth[k] <= high + DEPTH_SIGMA * abs(depth[k] / max(snr[k], 1e-9))
    return Found(float(fine[k]), float(error), float(snr[k]), float(depth[k]), float(before), float(reach), bool(snr[k] >= MIN_SNR and snr[k] >= before + GAIN and within))
