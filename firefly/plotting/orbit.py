"""
The system figure (ADR 0036): the orbit as the fit gives it, seen from above and as Earth sees it.

FROM THE FIT: a/R*, inclination, eccentricity, w, Rp/R*, limb darkening. FROM THE ARCHIVE: the star's radius, temperature
and mass, the planet's mass (the star's reflex orbit, which is drawn larger than life by the factor printed on it).
"""
import numpy as np
from matplotlib import pyplot as plt

from .system import PLANET_COLOURS, SystemInfo, planet_class, star_colour
from .textures import star_image

M_SUN_IN_MEARTH = 332946.0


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


def reflex_ratio(info):
    """Planet mass over star mass from the archive, or NaN."""
    return info.mass / (info.mstar * M_SUN_IN_MEARTH) if np.isfinite(info.mass) and np.isfinite(info.mstar) else np.nan


def _disc(ax, xy, radius, colour, **kw):
    ax.add_patch(plt.Circle(xy, radius, fc=colour, **kw))


def draw_from_above(ax, info, name='', minimum=0.0, caption=True):
    """
    The orbit seen from above on `ax`, turned so that Earth is to the right: the planet at mid-transit is then on the right,
    between the star and us. The star's reflex orbit is drawn larger by a printed factor (archive masses). `minimum` is the
    smallest radius, as a fraction of the view, a disc is drawn with (a planet is tiny next to its orbit).
    """
    star = star_colour(info.teff)
    label, _ = planet_class(info.rp_earth, info.mass)
    nu, x, y = orbit_points(info.a, info.ecc, info.w)
    turn = -np.radians(90.0 - info.w)                  # the transit direction is at true anomaly 90 - w
    c, s_ = np.cos(turn), np.sin(turn)
    rot = lambda px, py: (px * c - py * s_, px * s_ + py * c)
    ox, oy = rot(x, y)
    ax.plot(ox, oy, color='#808080', lw=1.0, ls='--')
    nu_t = np.radians(90.0 - info.w)
    r_t = info.a * (1 - info.ecc ** 2) / (1 + info.ecc * np.cos(nu_t))
    pt = rot(r_t * np.cos(nu_t), r_t * np.sin(nu_t))
    q = reflex_ratio(info)
    factor = 1.0
    off = (0.0, 0.0)
    if np.isfinite(q) and q > 0:
        factor = float(10 ** np.round(np.log10(max(1.0, 0.04 / q))))
        ax.plot(-q * ox * factor, -q * oy * factor, color='#b08a2e', lw=1.0)
        off = (-q * pt[0] * factor, -q * pt[1] * factor)
    lim = info.a * (1 + info.ecc) * 1.35
    R = max(1.0, minimum * lim)
    ax.imshow(star_image(info, 200, name), extent=[off[0] - 1.5 * R, off[0] + 1.5 * R, off[1] - 1.5 * R, off[1] + 1.5 * R], origin='lower', zorder=3)
    pr = max(info.k, minimum * lim * 0.6)
    ax.add_patch(plt.Circle(pt, pr, fc=PLANET_COLOURS.get(label, '#808080'), ec='#333333', lw=0.5, zorder=4))
    ax.plot([0, pt[0]], [0, pt[1]], color='#bbbbbb', lw=0.6, ls=':')
    ax.annotate('', xy=(lim * 1.30, pt[1] * 1.0), xytext=(abs(pt[0]) * 1.12 + 0.02 * lim, pt[1]),
                arrowprops=dict(arrowstyle='->', color='#666666'), annotation_clip=False)
    ax.text(lim * 1.2, pt[1] + 0.10 * lim, 'to Earth', color='#666666', fontsize=7.5, ha='center', va='bottom')
    ax.set_aspect('equal')
    ax.set_xlim(-lim, lim * 1.32)
    ax.set_ylim(-lim, lim)
    ax.axis('off')
    return factor, q


def system_figure(info, name, path):
    """Write the two views of `info` (a SystemInfo) to `path`."""
    fig, (top, sky) = plt.subplots(1, 2, figsize=(12, 5.6), gridspec_kw=dict(width_ratios=[1, 1.25]))
    star = star_colour(info.teff)
    label, how = planet_class(info.rp_earth, info.mass)
    pcol = PLANET_COLOURS[label]
    # ---- from above, Earth to the right
    factor, q = draw_from_above(top, info, name)
    note = f'a/R* = {info.a:.2f} (fit)   e = {info.ecc:.3f}, w = {info.w:.0f}° (fit)'
    if np.isfinite(q):
        note += f"\nstar's reflex orbit (gold) drawn x{factor:g} (archive masses, Mp/M* = {q:.1e})"
    top.set_title('from above', fontsize=11)
    top.text(0.5, 0.0, note, transform=top.transAxes, ha='center', va='top', fontsize=9, color='#333333')
    # ---- as Earth sees it, to scale: the star, the orbit (the far side dashed) and the planet at mid-transit
    X, Y, depth = sky_points(info.a, info.inc, info.ecc, info.w)
    sky.imshow(star_image(info, 500, name), extent=[-1.5, 1.5, -1.5, 1.5], origin='lower', zorder=2)
    sky.set_xlim(-1.5, 1.5)
    front, back = np.where(depth > 0, 1.0, np.nan), np.where(depth > 0, np.nan, 1.0)
    sky.plot(X * front, Y * front, color='#222222', lw=1.4, zorder=5)
    sky.plot(X * back, Y * back, color='#888888', lw=1.0, ls='--', zorder=1)
    sky.add_patch(plt.Circle((0, info.b), info.k, fc='#16100a', ec='#6b4b2b', lw=0.7, zorder=6))
    sky.set_aspect('equal')
    sky.set_xlim(-info.a * 1.1, info.a * 1.1)
    span = max(2.0, abs(Y).max() * 1.2)
    sky.set_ylim(-span, span)
    sky.set_xlabel('stellar radii')
    sky.set_title(f'as Earth sees it  (i = {info.inc:.2f}°, b = {info.b:.2f}, Rp/R* = {info.k:.3f}; all fit)', fontsize=11)
    sizes = np.isfinite(info.rstar)
    fig.suptitle(f'{name}: {label} planet (estimate from {how})'
                 + (f', host star R* = {info.rstar:.2f} R$_\\odot$' if sizes else '')
                 + (f', {info.teff:.0f} K (archive)' if np.isfinite(info.teff) else ''), fontsize=12)
    fig.savefig(path, bbox_inches='tight', dpi=150)
    plt.close(fig)
