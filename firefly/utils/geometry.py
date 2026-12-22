"""
The geometry of a transit.
"""
import math


def impact_parameter(a, inc, ecc=0.0, w=90.0):
    """Impact parameter at mid-transit, b = a cos i (1 - e^2) / (1 + e sin w), in stellar radii (`a` is a/R*, `inc` and `w` in degrees)."""
    return float(a * math.cos(math.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * math.sin(math.radians(w))))
