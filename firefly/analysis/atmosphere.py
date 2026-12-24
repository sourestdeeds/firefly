"""
What the atmosphere of a planet can do to a fit of several filters, and what it cannot (ADR 0079): the radius of the planet differs between filters by a few scale heights and no more, and an atmosphere
that is thicker on one side moves the mid-time by a few seconds.
"""
import math

import numpy as np

from ..utils.constants import R_JUP, R_SUN

GRAVITY, BOLTZMANN, DALTON, M_JUP = 6.6743e-11, 1.380649e-23, 1.66054e-27, 1.89813e27          # SI
MU = 2.3                # mean weight of a molecule of hydrogen and helium: anything heavier has a thinner atmosphere
MOST = 6.               # scale heights by which a broad band may differ from another: no paper gives a limit; ours is between the good filters and the bad one of our own fits, and is on trial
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


def odd_one(found):
    '''
    The best measured filter, if it is the one that differs: more than half of the others, and at least two, are far from it in what `compare` returned. None otherwise.
    '''
    far = sum(c['far'] for c in found)
    return found[0]['with'] if far >= 2 and 2 * far > len(found) else None


def late_by(height, P, a, b, k, heights=UNEVEN):
    '''
    How many seconds the fitted mid-time moves if one side of the planet is larger than the other by `heights` scale heights of `height` (in units of the star's radius), as Murphy et al. 2024
    (arXiv:2407.17564) derive it: the mean shift of the first and the last contact against a round planet of the same area, and what the fit of a round planet adds to it. `P` in days, `k` is Rp/R*.
    '''
    large, small = k + heights * height / 2, k - heights * height / 2
    if not all(math.isfinite(v) for v in (height, P, a, b, k)) or P <= 0 or a <= 0 or small <= 0 or large >= 1 or abs(b) >= 1 + small:
        return math.nan
    even = math.sqrt((large ** 2 + small ** 2) / 2)
    contact = lambda r: math.sqrt((1 + r) ** 2 - b ** 2)                    # the distance of the planet from the middle of its path at a contact
    speed = 2 * math.pi * a / (P * 86400)
    return ((contact(large) - contact(small)) + (math.sqrt(1 - even ** 2) - math.sqrt(1 - large ** 2))) / (2 * speed)
