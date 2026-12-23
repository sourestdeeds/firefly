"""
How long the transit lasts, from the lightcurves alone (ADR 0071, step 1), to check the archive, the priors and the fit with.

The curves are folded on the ephemeris and a trapezoid with a curved floor is fitted: a length, an ingress, a depth, the bend of the floor and how late the middle is, with a level and a quadratic baseline
for each curve. It knows nothing of the planet's a/R*, its inclination, its star or TransitFit, so an agreement with those is worth something. Nothing here changes a fit.

Limb darkening softens the edges of a transit, so a trapezoid reads it 2 to 4% short, and a grazing one 8%. `straighten` finds what a transit of that depth and ingress reads and divides by it.
"""
import math
from functools import lru_cache

import batman
import numpy as np
from scipy.optimize import least_squares

from ..utils.binning import red_noise_beta
from ..utils.geometry import circular_twin
from .ephemeris import GENERIC_LD, transit_shape
from .fast_fit import Data, design_sums
from .preflight import contacts

BIN_MINUTES = 10
TOLERANCE = 0.05               # sound fits of ours are within 4% of the data, failed ones from 5% (ADR 0071)
SIGMA = 3.0                    # and beyond this many errors
STATED = 0.10                  # the archive's own duration, whose origin is another paper's, is allowed more
STEP = 0.05                    # points further apart than this share of the transit are long exposures, which stretch it: it is not measured
BEND = (-0.2, 1.0)             # of the floor: the extra depth in the middle as a share of the depth at its edge


def trapezoid(tau, length, ingress, bend):
    '''The dip at the times `tau` from the middle, 1 at the edge of the floor: `length` is between the middles of ingress and egress, all in one unit.'''
    x, inner = np.abs(tau), max((length - ingress) / 2, 0.)
    dip = np.clip(((length + ingress) / 2 - x) / ingress, 0., 1.)
    return np.where(x < inner, 1 + bend * (1 - (x / inner) ** 2), dip) if inner > 0 else dip


@lru_cache(maxsize=4096)
def reading(k, b):
    '''What a trapezoid reads of a noiseless transit of Rp/R* `k` and impact parameter `b`: (length, ingress / length, depth), the length in units of first to fourth contact.'''
    a = 20.                                       # far enough out that the shape depends on k and b alone
    shape = transit_shape(1., k, a, math.degrees(math.acos(b / a)))
    half = math.asin(math.sqrt((1 + k) ** 2 - b ** 2) / a / math.sin(math.radians(shape.inc))) / (2 * math.pi)
    x = np.linspace(0, 1.5, 400)                  # in halves of the transit
    flux = batman.TransitModel(shape, x * half).light_curve(shape)
    k2 = 1 - flux[0]
    found = least_squares(lambda p: (1 - flux) / k2 - p[2] * trapezoid(x, 2 * p[0], 2 * p[0] * p[1], p[3]), [0.9, 0.15, 0.9, 0.1],
                          bounds=([0.05, 0.005, 0.1, BEND[0]], [1.4, 0.95, 1.5, BEND[1]]), diff_step=1e-3, max_nfev=200).x
    return float(found[0]), float(found[1]), float(found[2] * k2)


def straighten(length, share, depth):
    '''
    First to fourth contact of the transit that a trapezoid reads as `length`, an ingress of `share` of it and a `depth`: Rp/R* and the impact parameter are chosen so that a transit with generic
    limb darkening reads the same depth and share, and `length` is divided by what it reads of that one. In the unit of `length`.
    '''
    grid = np.linspace(0, 0.98, 15)
    k = math.sqrt(max(depth, 1e-6))
    best = None
    for b in grid:
        size = k
        for _ in range(4):                        # the depth fixes the radius at this b
            size = float(np.clip(size * math.sqrt(depth / reading(round(size, 4), round(b, 3))[2]), 0.003, 0.5))
        away = abs(reading(round(size, 4), round(b, 3))[1] - share)
        if best is None or away < best[0]:
            best = (away, size, b)
    return length / reading(round(best[1], 4), round(best[2], 3))[0]


def of_geometry(P, rp, a, inc, ecc=0., w=90.):
    '''First to fourth contact in minutes of a transit with these parameters (`P` in days, `inc` and `w` in degrees), or NaN if the planet misses the star.'''
    if ecc:
        a, inc = (float(v) for v in circular_twin(a, inc, ecc, w))
    return contacts(transit_shape(P, rp, a, inc))


def differs(minutes, found, tolerance=TOLERANCE, error=0.):
    '''Whether a duration of `minutes`, with its `error`, is not that of the data (`found`, what `measure` returns): by more than `tolerance` of it and more than SIGMA errors.'''
    gap = abs(minutes - found['duration'])
    return bool(gap > tolerance * found['duration'] and gap > SIGMA * math.hypot(found['error'], error))


def measure(curves, P, t0, guess):
    '''
    The duration of the transits in `curves`, a list of (time, flux, error) arrays, folded on `P` and `t0` (days). `guess` is a first idea of it in minutes. Returns a dict with the `duration`, first
    to fourth contact, and its `error` in minutes, how `late` the middle is (a few minutes off, a fixed one would make a precise transit look far too long), the `depth`, its `snr` and the number of `curves`; or None if no transit can be measured or the exposures are long. The errors are scaled up by the scatter and the red noise about the fit, as those of ADR 0054 are.
    '''
    curves = [c for c in curves if len(c[0]) > 20 and np.median(c[1]) > 0]
    if not curves:
        return None
    data = Data(curves)
    tau = (((data.t - t0) / P + 0.5) % 1.0 - 0.5) * P
    minutes = tau * 1440.

    def solve(theta):
        length, share, depth, bend, late = theta
        m = 1 - depth * trapezoid(minutes - late, length, share * length, bend)
        N, b, _ = design_sums(data, m, tau)
        c = np.linalg.solve(N, b[..., None])[..., 0]
        fitted = c[data.seg, 0] * m
        for j in range(1, data.k):
            fitted += c[data.seg, j] * tau ** j
        return (data.f - fitted) / data.e

    reach = 2 * float(np.max(np.abs(minutes)))
    low, high = np.array([5., 0.01, 0., BEND[0], -reach / 4]), np.array([max(reach, 10.), 0.95, 0.5, BEND[1], reach / 4])
    best = None
    for first in guess * np.array([0.6, 0.8, 1., 1.25, 1.6]):       # the archive's can be far off: the answer must not depend on it
        start = np.clip([first, 0.15, 0.005, 0.15, 0.], low + 1e-6, high - 1e-6)
        try:
            found = least_squares(solve, start, bounds=(low, high), x_scale=[10., 0.1, 0.005, 0.2, 5.], diff_step=1e-3, max_nfev=60)
        except (np.linalg.LinAlgError, ValueError):
            continue
        if best is None or found.cost < best.cost:
            best = found
    if best is None:
        return None
    length, share, depth, _, late = (float(v) for v in best.x)
    residual, free = solve(best.x), max(len(data.t) - 5 - data.k * data.n_curves, 1)
    order = np.argsort(tau)
    beta = red_noise_beta(tau[order], (residual * data.e)[order], data.e[order], BIN_MINUTES / 1440.)
    factor = max(1., math.sqrt(2 * best.cost / free), beta if np.isfinite(beta) else 1.)
    try:
        covariance = np.linalg.inv(best.jac.T @ best.jac) * factor ** 2
    except np.linalg.LinAlgError:
        return None
    total = np.array([1 + share, length, 0., 0., 0.])                    # d(length + ingress) / d(theta)
    errors = np.sqrt(np.clip(np.diag(covariance), 0, None))
    if not (np.all(np.isfinite(errors)) and errors[2] > 0):
        return None
    whole = straighten(length, share, depth)
    if np.median(np.concatenate([np.diff(np.sort(c[0])) for c in curves])) * 1440. > STEP * whole:
        return None
    return dict(duration=whole, error=float(math.sqrt(max(total @ covariance @ total, 0.))) * whole / (length * (1 + share)), depth=depth, snr=depth / float(errors[2]), curves=data.n_curves, late=late)
