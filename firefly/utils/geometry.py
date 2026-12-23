"""
The geometry of a transit.
"""
import math

import numpy as np


def impact_parameter(a, inc, ecc=0.0, w=90.0):
    """Impact parameter at mid-transit, b = a cos i (1 - e^2) / (1 + e sin w), in stellar radii (`a` is a/R*, `inc` and `w` in degrees)."""
    return float(a * math.cos(math.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * math.sin(math.radians(w))))


def stretch(ecc, w):
    """
    g = (1 + e sin w) / sqrt(1 - e^2) (`w` in degrees): the a/R* of the circular orbit with the same transit over that of the eccentric one (Dawson and Johnson 2012,
    arXiv:1203.5537, Eq. 3 to 5). The planet crosses the star g times as fast, at the same impact parameter.
    """
    return (1 + ecc * np.sin(np.radians(w))) / np.sqrt(1 - ecc ** 2)


def circular_twin(a, inc, ecc, w):
    """(a/R*, inclination) of the circular orbit with the same transit as the eccentric one of `a`, `inc` (degrees), `ecc` and `w` (degrees)."""
    g = stretch(ecc, w)
    cos_i = np.cos(np.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * np.sin(np.radians(w))) / g            # b is a cos i, and the same
    return a * g, np.degrees(np.arccos(np.clip(cos_i, -1, 1)))


def eccentric_twin(a, inc, ecc, w):
    """The inverse of `circular_twin`: (a/R*, inclination) of the orbit with `ecc` and `w` (degrees) whose transit is that of the circular one of `a` and `inc`."""
    g = stretch(ecc, w)
    cos_i = np.cos(np.radians(inc)) * g * (1 + ecc * np.sin(np.radians(w))) / (1 - ecc ** 2)
    return a / g, np.degrees(np.arccos(np.clip(cos_i, -1, 1)))
