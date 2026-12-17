"""
Procedural pictures of the host star and of the planet (ADR 0036). Illustrative: the surface patterns are made up
(seeded, so the same planet always looks the same); only the disc, the limb darkening and the class and temperature
that choose the colours mean anything.
"""
import zlib

import numpy as np
from matplotlib import colors
from scipy.ndimage import gaussian_filter

from .system import glow_weight, planet_colour, star_colour


def _noise(n, sigma, rng):
    """Smooth random field of size n x n, zero mean and unit spread."""
    f = gaussian_filter(rng.normal(size=(n, n)), sigma, mode='wrap')
    return (f - f.mean()) / f.std()


def seed_of(name):
    return zlib.crc32(str(name).encode())


def star_image(info, size=600, name=''):
    """RGBA of the limb darkened host star (fit's u1, u2) in its blackbody colour (archive Teff), with faint granulation."""
    g = np.linspace(-1.5, 1.5, size)
    X, Y = np.meshgrid(g, g)
    r2 = X ** 2 + Y ** 2
    mu = np.sqrt(np.clip(1 - r2, 0, 1))
    inten = np.clip(1 - info.u1 * (1 - mu) - info.u2 * (1 - mu) ** 2, 0, 1)
    rng = np.random.default_rng(seed_of(name))
    grain = 0.55 * _noise(size, size / 70, rng) + 0.45 * _noise(size, size / 28, rng)
    inten = np.clip(inten * (1 + 0.035 * grain * mu), 0, 1)
    base = np.array(star_colour(info.teff))
    # decoration: the limb looks redder as well as dimmer, as a cooler layer is seen there
    rgb = np.clip(base[None, None, :] * inten[..., None] ** np.array([0.8, 1.0, 1.35]), 0, 1)
    # decoration: a soft haze just outside the limb (a real limb is sharp; this is the glow of a camera, and it keeps a white star visible)
    r = np.sqrt(r2)
    halo = np.where(r > 1, 0.40 * np.exp(-(r - 1) / 0.07) * (r < 1.45), 0.0)
    rgb = np.where((r2 <= 1)[..., None], rgb, np.clip(base, 0, 1)[None, None, :] * 0.9)
    return np.dstack([rgb, np.where(r2 <= 1, 1.0, halo)])


def planet_image(label, teq, size=240, name='', light=(-0.75, 0.35)):
    """RGBA of a lit sphere of the planet's class: banded gas giant, soft ice giant or mottled rock, with the dayside glow of a hot one."""
    rng = np.random.default_rng(seed_of(name) + 1)
    g = np.linspace(-1, 1, size)
    X, Y = np.meshgrid(g, g)
    r2 = X ** 2 + Y ** 2
    Z = np.sqrt(np.clip(1 - r2, 0, 1))
    base = np.array(colors.to_rgb(planet_colour(label, teq)))
    lat = Y
    if label in ('Jovian', 'Neptunian/Jovian boundary'):
        warp = 0.18 * _noise(size, size / 25, rng)
        band = 0.5 + 0.5 * np.sin(lat * 9.5 + 2.2 * warp)
        fine = 0.5 + 0.5 * np.sin(lat * 27 + 3 * warp)
        tone = 0.65 * band + 0.35 * fine
        dark, bright = base * 0.62, np.clip(base * 1.18 + 0.06, 0, 1)
        tex = dark[None, None, :] + (bright - dark)[None, None, :] * tone[..., None]
        tex = tex * (1 + 0.05 * _noise(size, size / 12, rng))[..., None]
    elif label in ('Neptunian', 'gas-rich', 'radius-gap', 'Terran/Neptunian boundary'):
        band = 0.5 + 0.5 * np.sin(lat * 5 + 0.7 * _noise(size, size / 18, rng))
        tex = (base * 0.88)[None, None, :] + (0.16 * base)[None, None, :] * band[..., None]
    else:                                       # rock: mottled, with a few craters
        m = 0.5 * _noise(size, size / 30, rng) + 0.3 * _noise(size, size / 10, rng) + 0.2 * _noise(size, size / 4, rng)
        tex = base[None, None, :] * (1 + 0.16 * m)[..., None]
        for _ in range(14):
            cx, cy, rr = rng.uniform(-0.8, 0.8), rng.uniform(-0.8, 0.8), rng.uniform(0.04, 0.12)
            d = np.hypot(X - cx, Y - cy)
            tex = tex * (1 - 0.22 * (d < rr))[..., None] * (1 + 0.12 * ((d >= rr) & (d < rr * 1.25)))[..., None]
    # lit from one side (the star), a soft terminator
    L = np.array([light[0], light[1], np.sqrt(max(1 - light[0] ** 2 - light[1] ** 2, 0.05))])
    lit = np.clip(X * L[0] + Y * L[1] + Z * L[2], 0, 1)
    shade = 0.12 + 0.88 * lit ** 0.8
    rgb = tex * shade[..., None]
    # a hot planet glows on its own: blend the blackbody colour of its temperature in, more where it is hot
    w = glow_weight(teq)
    if w > 0:
        glow = np.array(star_colour(teq))
        rgb = rgb * (1 - 0.6 * w) + glow[None, None, :] * (0.6 * w) * lit[..., None]          # the dayside glows (Parmentier et al.: dayside above 2200 K), the nightside does not
    if label not in ('Terran', 'rocky', 'Terran/Neptunian boundary'):      # a thin atmosphere at the limb
        rim = np.clip((np.sqrt(r2) - 0.88) / 0.12, 0, 1) * (r2 <= 1)
        rgb = rgb + 0.18 * rim[..., None] * np.array([0.55, 0.75, 1.0]) * (0.3 + 0.7 * lit)[..., None]
    return np.dstack([np.clip(rgb, 0, 1), np.where(r2 <= 1, 1.0, 0.0)])


def earth_image(size=60, light=(-0.75, 0.35)):
    """RGBA of the Earth for scale: ocean, land, cloud, a thin atmosphere. Illustrative picture of a known planet."""
    rng = np.random.default_rng(7)
    g = np.linspace(-1, 1, size)
    X, Y = np.meshgrid(g, g)
    r2 = X ** 2 + Y ** 2
    Z = np.sqrt(np.clip(1 - r2, 0, 1))
    land = (0.6 * _noise(size, size / 8, rng) + 0.4 * _noise(size, size / 3, rng)) > 0.55
    cloud = np.clip(0.5 * _noise(size, size / 5, rng) + 0.2, 0, 1)
    rgb = np.where(land[..., None], np.array([0.34, 0.5, 0.25]), np.array([0.1, 0.25, 0.6]))
    rgb = rgb * (1 - 0.6 * cloud[..., None]) + 0.6 * cloud[..., None]
    L = np.array([light[0], light[1], np.sqrt(max(1 - light[0] ** 2 - light[1] ** 2, 0.05))])
    lit = np.clip(X * L[0] + Y * L[1] + Z * L[2], 0, 1)
    rgb = rgb * (0.12 + 0.88 * lit ** 0.8)[..., None]
    rim = np.clip((np.sqrt(r2) - 0.88) / 0.12, 0, 1) * (r2 <= 1)
    rgb = rgb + 0.2 * rim[..., None] * np.array([0.5, 0.7, 1.0]) * (0.3 + 0.7 * lit)[..., None]
    return np.dstack([np.clip(rgb, 0, 1), np.where(r2 <= 1, 1.0, 0.0)])
