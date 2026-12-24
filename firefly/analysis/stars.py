"""
a/R* from the star (ADR 0071, step 2): Kepler's third law with the mass and radius that each archive gives the star, to check the archive's own a/R* and the fitted one with. A transit fit measures a/R*
from the shape of the transit alone, so the two share nothing but the period. Nothing here changes a prior or a fit.
"""
import math

import numpy as np

from ..utils.constants import AU, R_SUN
from ..utils.star import MASS_FLOOR, RADIUS_FLOOR, a_from_kepler

FAR, SIGMA = 0.10, 3.0          # a value is questioned beyond both, and only if it is so from every star (Firefly's own numbers, from its saved runs)
SAME = 0.01                     # two archives that agree this well have one source, and count once


def ratios(planet, P, tables):
    '''
    a/R* of `planet`, whose period is `P` (days), from the star in each of `tables`, {name: archive table or None}: a list of (names, a/R*, its error), with the archives that agree within
    SAME under one entry. The error has the published floors of ADR 0051. An archive without the planet, or without a mass and a radius of its star, is left out.
    '''
    out = []
    for name, table in tables.items():
        if table is None:
            continue
        rows = table[table['pl_name'] == planet]
        if rows.empty:
            continue
        row = rows.iloc[0]
        mass, radius = (float(row.get(k, math.nan)) for k in ('st_mass', 'st_rad'))
        if not (mass > 0 and radius > 0 and P > 0):
            continue
        share = lambda key, value, floor: max(floor, float(np.nan_to_num(row.get(key, 0.) / value)))         # not capped as a prior's width is: a star that is hardly known must not question a fit
        value = a_from_kepler(P, mass) * AU / (radius * R_SUN)
        error = value * math.hypot(share('st_masserr1', mass, MASS_FLOOR) / 3, share('st_raderr1', radius, RADIUS_FLOOR))
        for k, (names, other, other_error) in enumerate(out):
            if abs(value / other - 1) < SAME:
                out[k] = (f'{names}, {name}', other, max(error, other_error))
                break
        else:
            out.append((name, value, error))
    return out


def questioned(a, stars, error=0.):
    '''Whether `a`, an a/R* with its `error`, is far from every one of `stars` (what `ratios` returns); False without any.'''
    return bool(stars) and bool(np.isfinite(a)) and all(abs(a - value) > max(FAR * value, SIGMA * math.hypot(spread, error)) for _, value, spread in stars)


def in_words(stars):
    '''The values of `stars` for a sentence: "4.48 (NASA) and 4.61 (EU, OEC)".'''
    return ' and '.join(f'{value:.2f} ({names})' for names, value, _ in stars)
