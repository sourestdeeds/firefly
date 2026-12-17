"""
The orbit as Earth sees it, for the star inset on the density figure (ADR 0036).

FROM THE FIT: a/R*, inclination, eccentricity and w. (A system figure with a view from above was drawn here too until the owner
dropped it, 2026-12-17.)
"""
import numpy as np


def orbit_points(a, ecc, w, n=721):
    """Planet positions on its orbit in the orbital plane, in stellar radii: (true anomaly, x, y), x towards periastron."""
    nu = np.linspace(0, 2 * np.pi, n)
    r = a * (1 - ecc ** 2) / (1 + ecc * np.cos(nu))
    return nu, r * np.cos(nu), r * np.sin(nu)


def sky_points(a, inc, ecc, w, n=721):
    """The orbit as Earth sees it, in stellar radii: (x, y, depth), depth > 0 meaning the planet is in front of the star."""
    nu, _, _ = orbit_points(a, ecc, w, n)
    r = a * (1 - ecc ** 2) / (1 + ecc * np.cos(nu))
    phi = nu + np.radians(w)
    return r * np.cos(phi), r * np.sin(phi) * np.cos(np.radians(inc)), r * np.sin(phi) * np.sin(np.radians(inc))
