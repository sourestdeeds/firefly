"""
What the atmosphere of a planet can do to a fit of several filters, and what it cannot (ADR 0079): the radius of the planet differs between filters by a few scale heights and no more, and an atmosphere
that is thicker on one side moves the mid-time by a few seconds.
"""
import math

import numpy as np

from ..utils.constants import R_JUP, R_SUN

GRAVITY, BOLTZMANN, DALTON, M_JUP = 6.6743e-11, 1.380649e-23, 1.66054e-27, 1.89813e27          # SI
MU = 2.3                # mean weight of a molecule of hydrogen and helium: anything heavier has a thinner atmosphere
MOST = 12.              # scale heights by which a broad band may differ from another
SIGMA, SHARE = 3., 0.03         # and the errors and the share of the radius that a difference has to pass as well
UNEVEN = 5.             # scale heights by which one side of a planet may be larger than the other: the most that Murphy et al. 2024 consider


def scale_height(teff, a, mass, radius, star):
    '''
    The scale height in units of the star's radius, or NaN if a number is missing. `teff` is that of the star (K), `a` is a/R*, `mass` and `radius` are the planet's (Jupiter's) and `star` the star's
    radius (the Sun's). The planet is taken to reflect nothing and to be as warm everywhere.
    '''
    try:
        numbers = [float(v) for v in (teff, a, mass, radius, star)]
    except (TypeError, ValueError):
        return math.nan
    if not all(math.isfinite(v) and v > 0 for v in numbers):
        return math.nan
    teff, a, mass, radius, star = numbers
    gravity = GRAVITY * mass * M_JUP / (radius * R_JUP) ** 2
    return BOLTZMANN * teff / math.sqrt(2 * a) / (MU * DALTON * gravity) / (star * R_SUN)


def of_planet(row, a):
    '''
    The scale height of the planet in `row`, a row of NASA's table, for a fit with a/R* `a`: with the mass less its error, so rather too large than too small. NaN without a mass that was measured.
    '''
    if 'pl_bmassprov' not in row or 'pl_bmassjerr2' not in row or 'M-R' in str(row['pl_bmassprov']):       # a table from before 0.69.0 has neither; a mass from a radius says nothing of it
        return math.nan
    error = abs(float(row['pl_bmassjerr2']))
    if not math.isfinite(error):                    # an upper limit has none
        return math.nan
    return scale_height(row['st_teff'], a, float(row['pl_bmassj']) - error, row['pl_radj'], row['st_rad'])


def compare(radii, height, most=MOST):
    '''
    Each filter's radius against the best measured one. `radii` is {filter: (Rp/R*, error)} and `height` the scale height in units of the star's radius. Returns a list of dicts with the `filter`, the
    one it is compared `with`, the `share` by which it is larger, its `heights` and `errors`, and whether it is `far`: more than an atmosphere, the errors and SHARE allow.
    '''
    radii = {k: (float(v), float(e)) for k, (v, e) in radii.items() if np.isfinite([v, e]).all() and v > 0 and e > 0}
    if len(radii) < 2 or not (math.isfinite(height) and height > 0):
        return []
    best = min(radii, key=lambda k: radii[k][1])
    out = []
    for k, (value, error) in radii.items():
        if k == best:
            continue
        gap = value - radii[best][0]
        row = dict(filter=k, share=gap / radii[best][0], heights=gap / height, errors=gap / math.hypot(error, radii[best][1]))
        out.append(dict(row, **{'with': best}, far=abs(row['heights']) > most and abs(row['errors']) > SIGMA and abs(row['share']) > SHARE))
    return out


def late_by(height, P, a, b, heights=UNEVEN):
    '''
    How many seconds the mid-time of a transit moves if one side of the planet is larger than the other by `heights` scale heights of `height` (in units of the star's radius): half of what the contact on
    that side moves by. `P` in days; the path is taken as straight.
    '''
    if not all(math.isfinite(v) for v in (height, P, a, b)) or abs(b) >= 1:
        return math.nan
    speed = 2 * math.pi * a / (P * 86400)
    return 0.5 * heights * height / speed / math.sqrt(1 - b ** 2)
