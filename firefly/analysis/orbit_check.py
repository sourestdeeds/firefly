"""
The archive's eccentric orbit against the star's radial velocities (ADR 0071, step 3), for a planet whose a/R* is converted with it (ADR 0066): a wrong eccentricity there puts a/R* off and nothing in
the transit shows it. A weak check, since the archive's value is often from the same velocities. Nothing here changes a fit.
"""
import math

import numpy as np

from ..utils.geometry import stretch

SHARE, SIGMA = 0.03, 3.0        # the factors in a/R* disagree beyond both; the first is what makes an eccentricity matter at all (ADR 0066)


def factor(orbit, draws=20000, seed=0):
    '''(g, its error) of `orbit`, a dict of ecc, w (degrees) and their errors: a/R* of the circular orbit with the same transit over the true one.'''
    rng = np.random.default_rng(seed)
    ecc, w = np.clip(rng.normal(orbit['ecc'], orbit['ecc_err'], draws), 0, 0.99), rng.normal(orbit['w'], orbit['w_err'], draws)
    low, high = np.percentile(stretch(ecc, w), (16, 84))
    return float(orbit['g']), float((high - low) / 2)


def compare(orbit, found):
    '''(g of `orbit`, its error, g of the velocities, its error) from what `velocities()` returns, or None if it says nothing of the orbit.'''
    if not found or found.get('orbit') == 'not judged':
        return None
    value, error = found['a_circular_over_true'][:2]
    return (*factor(orbit), float(value), float(error)) if math.isfinite(value) and math.isfinite(error) else None


def disagree(used, used_error, seen, seen_error):
    '''Whether the two factors of `compare` are more than SHARE and SIGMA errors apart.'''
    gap = abs(used - seen)
    return bool(gap > SHARE * seen and gap > SIGMA * math.hypot(used_error, seen_error))
