"""
Binning a folded or time-ordered curve (used by the density plot and the timing fits).
"""
import numpy as np


def bin_curve(phase, flux, residual, error, width):
    '''
    Bin a folded curve into bins of `width` in phase, starting at the first point. Each
    bin holds the weighted mean (weights 1/error^2) of the flux and the residual of its
    points; empty bins are dropped. Returns (phase, flux, residual, points in bin) arrays.
    '''
    index = np.floor((phase - phase.min()) / width).astype(int)
    keep, inverse = np.unique(index, return_inverse=True)
    weight = 1 / np.square(error)
    total = np.bincount(inverse, weights=weight)
    mean = lambda v: np.bincount(inverse, weights=weight * v) / total
    centre = phase.min() + (keep + 0.5) * width
    return centre, mean(flux), mean(residual), np.bincount(inverse)


def red_noise_beta(position, residual, error, width):
    '''
    The ratio of the binned scatter of `residual` to what white noise would give (the beta
    factor in the form of Winn et al. 2008): the standard deviation of the weighted bin means
    over sigma / sqrt(mean points per bin) times sqrt(M / (M - 1)) for M bins, with sigma the
    standard deviation of the unbinned residuals. `position` is the time or phase, `width` the
    bin width in the same unit. Returns nan with fewer than two bins.
    '''
    position, residual = np.asarray(position, float), np.asarray(residual, float)
    _, _, binned, counts = bin_curve(position, residual, residual, np.asarray(error, float), width)
    m = len(counts)
    if m < 2:
        return np.nan
    return np.std(binned) / (np.std(residual) / np.sqrt(counts.mean()) * np.sqrt(m / (m - 1)))
