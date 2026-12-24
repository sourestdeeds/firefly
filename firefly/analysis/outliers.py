"""
Points of a light curve that lie far from their neighbours (ADR 0080): cosmic rays, a detector at its limit, stray light.
"""
import numpy as np
from scipy.ndimage import median_filter

MINUTES, POINTS = 3., 11        # the running median is over this time, and at least this many points
PART, FEWEST = 0.25, 7          # but never over more than this part of the transit, which it would cut, nor over fewer points than this
SIGMA = 8.                      # robust scatters from it at which a point is bad
MANY = 0.02                     # the share of bad points above which the depth of a curve is not to be trusted


def bad_points(time, flux, duration, sigma=SIGMA):
    '''
    Which points of a curve are bad, as a boolean array in the order given: over `sigma` robust scatters from the running median. `time` in days and `duration`, that of the
    transit, in minutes. A point that is not a number is not bad here. None is in a curve that cannot tell: under 3 times POINTS, or with too few points in the transit.
    '''
    time, flux = np.asarray(time, float), np.asarray(flux, float)
    bad, good = np.zeros(len(flux), bool), np.flatnonzero(np.isfinite(time) & np.isfinite(flux))
    if len(good) < 3 * POINTS:
        return bad
    order = good[np.argsort(time[good])]
    step = np.median(np.diff(time[order])) * 1440
    if not step > 0 or not duration > 0:
        return bad
    wide = int(min(max(POINTS, MINUTES / step), PART * duration / step))
    wide -= 1 - wide % 2                          # odd, so that a point is in the middle
    if wide < FEWEST:
        return bad
    away = flux[order] - median_filter(flux[order], wide, mode='reflect')           # 'nearest' would repeat a bad first or last point until it is the median
    scatter = 1.4826 * np.median(np.abs(away))
    bad[order] = np.abs(away) > sigma * scatter if scatter > 0 else False
    return bad
