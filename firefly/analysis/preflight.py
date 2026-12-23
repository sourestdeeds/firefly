"""
Before the fit, is the transit in the data (ADR 0054)?

The depth of the transit at the predicted times, measured in the curves that were cut with the archive's transit shape and a straight
baseline, and how clearly it stands out: the depth over its error, with the error enlarged for red noise (Pont, Zucker & Queloz 2006,
arXiv:astro-ph/0608597). It advises: nothing it finds changes a fit.
"""
import math

import batman
import numpy as np
from pandas import read_csv

from ..utils.binning import red_noise_beta
from .ephemeris import BIN_MINUTES, covers_the_transit, transit_shape

# A search of 2 x 10^5 TESS light curves has about one statistical false positive at this S/N (Sullivan et al. 2015, arXiv:1506.03845).
# The times are known here, so it is stricter than chance needs.
MIN_SNR = 7.1
DEPTH_SIGMA = 3.0           # errors by which the depth must be outside the prior on Rp/R* before a warning


def contacts(shape):
    '''First to fourth contact of a batman shape (`transit_shape`), in minutes, or NaN if the planet misses the star.'''
    i = math.radians(shape.inc)
    chord = (1 + shape.rp) ** 2 - (shape.a * math.cos(i)) ** 2
    if chord <= 0:
        return math.nan
    return shape.per * 1440. / math.pi * math.asin(min(math.sqrt(chord) / (shape.a * math.sin(i)), 1.))


def curve_depth(time, flux, error, centre, t14, shape):
    '''
    The depth of one transit in units of the depth of `shape` (a batman shape), with its error: (depth, error), or None if the curve does not
    cover the transit. A straight baseline and the shape at `centre` (days) are fitted by linear least squares. The error is scaled up by the larger of 1, the square root
    of the reduced chi-squared and beta (red noise in bins of BIN_MINUTES), as the mid-times of ADR 0015 are. `t14` in minutes.
    '''
    time, flux, error = (np.asarray(v, float) for v in (time, flux, error))
    good = np.isfinite(time) & np.isfinite(flux) & np.isfinite(error) & (error > 0)
    time, flux, error = time[good], flux[good], error[good]
    if not covers_the_transit(time, centre, t14)[0]:
        return None
    scale = np.median(flux)
    flux, error = flux / scale, error / scale
    shape.t0 = centre
    dip = 1 - batman.TransitModel(shape, time).light_curve(shape)
    design = np.vstack([np.ones(len(time)), time - centre, -dip]).T
    weighted = design / error[:, None]
    try:
        covariance = np.linalg.inv(weighted.T @ weighted)
    except np.linalg.LinAlgError:
        return None
    level, slope, drop = covariance @ (weighted.T @ (flux / error))
    residual = flux - design @ (level, slope, drop)
    beta = red_noise_beta(time, residual, error, BIN_MINUTES / 1440.)
    spread = math.sqrt(float(np.sum((residual / error) ** 2)) / (len(time) - 3))
    factor = max(1., spread, beta if np.isfinite(beta) else 1.)
    return float(drop / level), float(factor * math.sqrt(covariance[2, 2]) / level)


def mean_depth(found):
    '''The weighted mean of (depth, error) pairs and its error, scaled up by the scatter between them when that is larger than their errors say.'''
    depths, errors = np.array(found).T
    weight = errors ** -2.
    depth = float(np.sum(weight * depths) / np.sum(weight))
    error = float(np.sum(weight) ** -0.5)
    if len(found) > 1:
        error *= max(1., math.sqrt(float(np.sum(weight * (depths - depth) ** 2)) / (len(found) - 1)))
    return depth, error


def measure(curves, t0, P, rp, a, inc):
    '''
    The depth of the transits in `curves`, a list of (time, flux, error) arrays, at the times `t0` + n `P` (days), in units of the depth of a transit
    with Rp/R* `rp`, a/R* `a` and inclination `inc` (degrees). Returns a dict: depth, error, snr, curves (how many were measured) and expected
    (the mid-transit depth of the shape as a fraction of the flux), or None if the shape is no transit or no curve covers one. The error of the mean is scaled up by the
    scatter between the curves when that is larger than their errors say.
    '''
    shape = transit_shape(P, rp, a, inc)
    t14 = contacts(shape)
    if not math.isfinite(t14):
        return None
    shape.t0 = 0.
    expected = 1 - float(batman.TransitModel(shape, np.array([0.])).light_curve(shape)[0])
    found = []
    for time, flux, error in curves:
        centre = t0 + round((float(np.nanmedian(time)) - t0) / P) * P
        one = curve_depth(time, flux, error, centre, t14, shape)
        if one is not None:
            found.append(one)
    if not found or not expected > 0:
        return None
    depth, error = mean_depth(found)
    return dict(depth=depth, error=error, snr=depth / error, curves=len(found), expected=expected)


def judge(found, low, high):
    '''
    What a result of `measure` deserves: '' if nothing is wrong, else a sentence. `low` and `high` are the depths the prior on Rp/R* can reach, in the units of
    `found['depth']`.
    '''
    depth, error = found['depth'], found['error']
    if not found['snr'] >= MIN_SNR:
        return (f"no transit can be seen at the predicted times (S/N {found['snr']:.1f}, below {MIN_SNR}). The planet may be too shallow for this data, or the ephemeris may be wrong. "
                'The fit will continue, but its values should not be relied upon.')
    if depth + DEPTH_SIGMA * error < low or depth - DEPTH_SIGMA * error > high:
        return (f'the transit is {depth:.2f} +- {error:.2f} times as deep as expected, which is outside of the range allowed by the prior on Rp/R* ({low:.2f} to {high:.2f}). '
                'The radius of the planet or star in the archive may be wrong, the planet may only graze the star, or light from another star may be included.')
    return ''


def read_curves(paths):
    '''The (time, flux, error) arrays of split curve csvs.'''
    out = []
    for path in paths:
        table = read_csv(path)
        out.append(tuple(table.iloc[:, i].to_numpy(float) for i in range(3)))
    return out
