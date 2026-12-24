"""
The semi-major axis that follows from the star, by Kepler's third law, and how well (ADR 0051, 0071).
"""
import numpy as np

MASS_FLOOR, RADIUS_FLOOR = 0.05, 0.042     # systematic floors of a host's mass and radius, as fractions (Tayar et al. 2020, Eastman et al. 2022; ADR 0051)
A_WIDTH = 0.2                # the Gaussian width of the prior on a, as a fraction of its value (the original rule, no source)


def a_from_kepler(P, mass):
    '''
    Semi-major axis in AU from the period `P` (days) and the stellar mass (solar masses) by Kepler's third law, the planet's mass ignored
    (Winn, arXiv:1001.2010, Eq. 30 is the same law written for the stellar density). Returns a float.
    '''
    return float((mass * (P / 365.25) ** 2) ** (1 / 3))


def star_width(mass_error, radius_error, eccentricity=0.):
    '''
    The fractional width of a prior on a/R* that comes from the star (ADR 0051): Kepler's third law with the host's fractional `mass_error` and
    `radius_error`, neither taken as smaller than its published floor (nan counts as the floor), and in quadrature the `eccentricity` that a circular fit leaves
    out. Never more than A_WIDTH. Returns a float.
    '''
    known = lambda v: float(v) if np.isfinite(v) else 0.
    return float(min(np.sqrt((max(known(mass_error), MASS_FLOOR) / 3) ** 2 + max(known(radius_error), RADIUS_FLOOR) ** 2 + known(eccentricity) ** 2), A_WIDTH))
