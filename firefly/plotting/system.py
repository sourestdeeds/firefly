"""
What the folded figure shows of the host star and the planet (ADR 0036).

Every number carries its source. FROM THE FIT: Rp/R*, a/R*, inclination, eccentricity, w, limb darkening, hence the
impact parameter and the contacts. FROM THE ARCHIVE: the host's radius and temperature, the planet's mass. ILLUSTRATIVE:
the planet's class (and so its look) and the star's colour, which are estimates, not measurements.

These are plain functions of numbers so that they can be tested without drawing anything.
"""
from dataclasses import dataclass, field

import numpy as np
from pandas import read_csv

from ..analysis.posterior import read_orbit, read_posterior
from ..utils.geometry import impact_parameter

R_SUN_IN_RJUP = 9.731      # R_sun / R_Jup (IAU nominal values 6.957e8 m / 7.1492e7 m)
R_SUN_IN_REARTH = 109.1    # R_sun / R_earth (6.957e8 m / 6.3781e6 m)
M_JUP_IN_MEARTH = 317.83   # M_Jup / M_earth
# Chen & Kipping (2017, arXiv:1603.08614), Table 1: the transition masses between classes, with the 68% interval
TERRAN_TO_NEPTUNIAN = (2.04, 0.59, 0.66)       # M_earth: value, lower error, upper error
NEPTUNIAN_TO_JOVIAN = (0.414, 0.065, 0.057)    # M_Jup
# Chen & Kipping (2017), Table 1: the mass-radius relation of each class, R = C M^S (earth units), the segments joined at the
# transitions (their Eq. 5, a continuous broken power law), with the fractional scatter of the radius
TERRAN_C, S_TERRAN, S_NEPTUNIAN, S_JOVIAN = 1.008, 0.279, 0.589, -0.044
SCATTER = {'Terran': 0.0403, 'Neptunian': 0.146, 'Jovian': 0.0737}
# Fulton et al. (2017, arXiv:1703.10375): few close-in planets between 1.5 and 2.0 R_earth
GAP = (1.5, 2.0)                               # R_earth


@dataclass
class SystemInfo:
    """One filter's star and planet as the inset draws them."""
    k: float                    # Rp/R*, fit
    a: float                    # a/R*, fit
    inc: float                  # degrees, fit
    ecc: float = 0.0            # fit (or the value it was fixed to)
    w: float = 90.0             # degrees, fit
    u1: float = 0.0             # quadratic limb darkening, fit
    u2: float = 0.0
    P: float = np.nan           # days, fit
    rstar: float = np.nan       # R_sun, archive
    teff: float = np.nan        # K, archive
    mass: float = np.nan        # planet mass in M_earth, archive (a transiting planet: M sin i is close to M)
    k_err: float = np.nan       # fit's errors (summary_output.csv); NaN where fixed
    a_err: float = np.nan
    inc_err: float = np.nan
    b_fit: float = np.nan       # b's own median and error where the run has them (ADR 0065): b of the medians of a/R* and i is another number
    b_fit_err: float = np.nan
    rstar_err: float = np.nan   # archive
    inc_archive: float = np.nan     # archive inclination (folded to 90 or less) and its error
    inc_archive_err: float = np.nan
    notes: list = field(default_factory=list)
    shared_only: bool = False       # for a plot of several filters: give a/R* and not the Rp/R* of one of them (ADR 0076)

    @property
    def b(self):
        return self.b_fit if np.isfinite(self.b_fit) else impact_parameter(self.a, self.inc, self.ecc, self.w)

    @property
    def teq(self):
        return equilibrium_temperature(self.teff, self.a)

    @property
    def b_err(self):
        """Error on b from the fit's errors on a/R* and i taken as independent: an upper estimate, since a and i are anticorrelated."""
        if np.isfinite(self.b_fit_err):
            return self.b_fit_err
        if not (np.isfinite(self.a_err) and np.isfinite(self.inc_err)):
            return np.nan
        i = np.radians(self.inc)
        return float(np.hypot(np.cos(i) * self.a_err, self.a * np.sin(i) * np.radians(self.inc_err)))

    @property
    def _rel_rp_err(self):
        e = [x for x in (self.k_err / self.k if self.k > 0 else np.nan, self.rstar_err / self.rstar if self.rstar > 0 else np.nan) if np.isfinite(x)]
        return float(np.sqrt(np.sum(np.square(e)))) if len(e) == 2 else np.nan       # both are needed: one alone would understate it

    @property
    def rp_jup(self):
        return self.k * self.rstar * R_SUN_IN_RJUP

    @property
    def rp_jup_err(self):
        return self.rp_jup * self._rel_rp_err

    @property
    def rp_earth_err(self):
        return self.rp_earth * self._rel_rp_err

    def inclination_mismatch(self):
        """(difference in degrees, True if flagged) of the fitted inclination against the archive's: flagged beyond max(3 combined sigma, 3 degrees), the width of ADR 0026 that held 95% of independent published values."""
        if not np.isfinite(self.inc_archive):
            return np.nan, False
        diff = abs(min(self.inc, 180 - self.inc) - self.inc_archive)
        sig = np.hypot(self.inc_err if np.isfinite(self.inc_err) else 0, self.inc_archive_err if np.isfinite(self.inc_archive_err) else 0)
        return float(diff), bool(diff > max(3 * sig, 3.0))

    @property
    def rp_earth(self):
        return self.k * self.rstar * R_SUN_IN_REARTH


def read_fit(exoplanet, filter_idx, folder='firefly_runs'):
    """
    The fit's geometry for one filter from output_parameters/summary_output.csv, as a SystemInfo with the fitted values
    (never the priors), or None if they cannot be read or the limb darkening is not quadratic.
    """
    try:
        table = read_csv(f'{folder}/{exoplanet}/output_parameters/summary_output.csv', dtype=str)
        rows = table[table['Filter'].isin(['-', str(filter_idx)])]
        value = lambda name: float(rows[rows['Parameter'] == name]['Best'].iloc[0])

        def error(name):
            try:
                e = abs(float(rows[rows['Parameter'] == name]['Error'].iloc[0]))
                return e if np.isfinite(e) and e > 0 else np.nan
            except (IndexError, ValueError):           # '-' for a fixed parameter
                return np.nan
        middle = read_posterior(f'{folder}/{exoplanet}/output_parameters')
        if ('a/r*', '-') in middle and ('inc', '-') in middle and ('rp/r*', str(filter_idx)) in middle:       # what the run reports (ADR 0065)
            a, inc, k, b = middle['a/r*', '-'], middle['inc', '-'], middle['rp/r*', str(filter_idx)], middle['b', '-']
            orbit = read_orbit(f'{folder}/{exoplanet}/output_parameters') or dict(ecc=value('ecc'), w=value('w'))
            return SystemInfo(k=k[0], a=a[0], inc=inc[0], ecc=orbit['ecc'], w=orbit['w'], u1=value('u0'), u2=value('u1'), P=value('P'),
                              k_err=(k[1] + k[2]) / 2, a_err=(a[1] + a[2]) / 2, inc_err=(inc[1] + inc[2]) / 2,
                              b_fit=b[0], b_fit_err=(b[1] + b[2]) / 2)
        return SystemInfo(k=value('rp/r*'), a=value('a/r*'), inc=value('inc'), ecc=value('ecc'), w=value('w'),
                          u1=value('u0'), u2=value('u1'), P=value('P'),
                          k_err=error('rp/r*'), a_err=error('a/r*'), inc_err=error('inc'))
    except (OSError, IndexError, KeyError, ValueError):
        return None


def add_archive(info, row):
    """Fill the archive's values (a row of the NASA table, or None) into `info`; what is missing stays NaN."""
    def get(name):
        try:
            value = float(row[name])
            return value if np.isfinite(value) and value > 0 else np.nan
        except (KeyError, TypeError, ValueError):
            return np.nan
    if row is None:
        info.notes.append('no archive row: sizes, colour and class unavailable')
        return info
    info.rstar, info.teff = get('st_rad'), get('st_teff')
    info.mass = get('pl_bmasse')
    info.rstar_err = get('st_raderr1')                # the archive's own error, or NaN: never a placeholder
    inc = get('pl_orbincl')
    if np.isfinite(inc):
        info.inc_archive = min(inc, 180 - inc)
        info.inc_archive_err = get('pl_orbinclerr1')
    return info


def planet_class(rp_earth=np.nan, mass_earth=np.nan, rp_err=np.nan):
    """
    (label, how) of the planet's class, an estimate.

    With a mass: the classes of Chen & Kipping (2017), Terran below 2.04 M_earth, Neptunian up to 0.414 M_Jup, Jovian
    above; within the 68% interval of a transition the class is reported as that boundary. Without one, from the radius
    with the gap of Fulton et al. (2017): under 1.5 R_earth rocky, 1.5 to 2.0 uncertain, above 2.0 gas-rich, each judged with the radius error (a radius whose interval reaches into the gap is 'radius-gap').
    """
    if np.isfinite(mass_earth) and mass_earth > 0:
        t1, d1, u1 = TERRAN_TO_NEPTUNIAN
        t2, d2, u2 = (x * M_JUP_IN_MEARTH for x in NEPTUNIAN_TO_JOVIAN)
        if t1 - d1 <= mass_earth <= t1 + u1:
            return 'Terran/Neptunian boundary', 'mass'
        if t2 - d2 <= mass_earth <= t2 + u2:
            return 'Neptunian/Jovian boundary', 'mass'
        return ('Terran' if mass_earth < t1 else 'Neptunian' if mass_earth < t2 else 'Jovian'), 'mass'
    if np.isfinite(rp_earth) and rp_earth > 0:
        e = rp_err if np.isfinite(rp_err) else 0.0
        if rp_earth + e < GAP[0]:
            return 'rocky', 'radius'
        if rp_earth - e > GAP[1]:
            return 'gas-rich', 'radius'
        return 'radius-gap', 'radius'          # the radius, within its error, may be in the gap
    return 'unknown', 'none'


PLANET_COLOURS = {      # illustrative
    'Terran': '#8c7b6b', 'rocky': '#8c7b6b', 'Terran/Neptunian boundary': '#7f8a96', 'radius-gap': '#7f8a96',
    'Neptunian': '#4f86c6', 'Neptunian/Jovian boundary': '#9a8fb0', 'gas-rich': '#8aa6c0', 'Jovian': '#c9a06a',
    'unknown': '#808080'}


def _lobe(lam, mu, s1, s2):
    return np.exp(-0.5 * ((lam - mu) / np.where(lam < mu, s1, s2)) ** 2)


def star_colour(teff):
    """
    sRGB colour (3 floats in 0-1) of a blackbody at `teff` K, brightest channel scaled to 1: Planck's law through the
    CIE 1931 colour matching functions (the multi-lobe fit of Wyman, Sloan & Shirley 2013), linear sRGB, then gamma.
    Decoration: a star's colour is not a blackbody's, and a screen is not the eye. NaN gives the Sun's 5772 K.
    """
    t = float(teff) if np.isfinite(teff) and teff > 0 else 5772.0
    lam = np.linspace(360.0, 830.0, 471)
    x = (1.056 * _lobe(lam, 599.8, 37.9, 31.0) + 0.362 * _lobe(lam, 442.0, 16.0, 26.7)
         - 0.065 * _lobe(lam, 501.1, 20.4, 26.2))
    y = 0.821 * _lobe(lam, 568.8, 46.9, 40.5) + 0.286 * _lobe(lam, 530.9, 16.3, 31.1)
    z = 1.217 * _lobe(lam, 437.0, 11.8, 36.0) + 0.681 * _lobe(lam, 459.0, 26.0, 13.8)
    m = lam * 1e-9
    planck = 1.0 / (m ** 5 * np.expm1(1.4388e-2 / (m * t)))
    xyz = np.array([np.trapezoid(planck * f, lam) for f in (x, y, z)])
    rgb = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]]) @ xyz
    rgb = np.clip(rgb, 0, None)
    rgb = rgb / rgb.max()
    return tuple(np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055))


def chromaticity(teff):
    """CIE xy of a blackbody, for checking `star_colour`'s colour matching functions."""
    lam = np.linspace(360.0, 830.0, 471)
    x = (1.056 * _lobe(lam, 599.8, 37.9, 31.0) + 0.362 * _lobe(lam, 442.0, 16.0, 26.7)
         - 0.065 * _lobe(lam, 501.1, 20.4, 26.2))
    y = 0.821 * _lobe(lam, 568.8, 46.9, 40.5) + 0.286 * _lobe(lam, 530.9, 16.3, 31.1)
    z = 1.217 * _lobe(lam, 437.0, 11.8, 36.0) + 0.681 * _lobe(lam, 459.0, 26.0, 13.8)
    m = lam * 1e-9
    planck = 1.0 / (m ** 5 * np.expm1(1.4388e-2 / (m * teff)))
    X, Y, Z = (np.trapezoid(planck * f, lam) for f in (x, y, z))
    return X / (X + Y + Z), Y / (X + Y + Z)


def archive_row(exoplanet):
    """The NASA archive's row of `exoplanet` (the loaded catalogue, else the copy in this folder's firefly_runs/data), or None."""
    try:
        from ..prior.archive import catalog
        table = catalog.nasa
        if table is None:
            table = read_csv('firefly_runs/data/nasa.csv.gz', low_memory=False)
        hit = table[table['pl_name'] == exoplanet]
        return hit.iloc[0] if len(hit) else None
    except Exception:
        return None


def system_info(exoplanet, filter_idx):
    """The fit and the archive's values for one filter, or None (with a printed line) if the fit's cannot be read."""
    info = read_fit(exoplanet, filter_idx)
    if info is None:
        print(f'Unable to draw the star and planet for {exoplanet}, as the fitted values could not be read.')
        return None
    return add_archive(info, archive_row(exoplanet))


# Temperature (ADR 0036). Thresholds from Sudarsky, Burrows & Hubeny 2003 (arXiv:astro-ph/0210216, read): Class IV, whose visible
# spectrum the alkali lines dominate, above about 900 K; Class V "roasters", silicate and iron clouds, equilibrium
# temperatures above about 1400 K. Parmentier et al. 2018 (arXiv:1805.00096, read in part): "ultra hot" dayside above 2200 K.
CLASS_IV, CLASS_V, ULTRA_HOT = 900.0, 1400.0, 2200.0


def equilibrium_temperature(teff, a, albedo=0.0):
    """T_eq = Teff sqrt(R*/2a) (1-A)^(1/4), heat shared over the whole planet (the 1/4 flux factor of the text above); A = 0 gives the upper end."""
    return float(teff * np.sqrt(0.5 / a) * (1 - albedo) ** 0.25) if np.isfinite(teff) and a > 0 else np.nan


def thermal_class(teq):
    """'V', 'IV' or 'cooler' for an equilibrium temperature in K (NaN: 'unknown')."""
    if not np.isfinite(teq):
        return 'unknown'
    return 'V' if teq >= CLASS_V else 'IV' if teq >= CLASS_IV else 'cooler'


def glow_weight(teq):
    """0 below 1400 K, rising to 1 at 2200 K: how much of the planet's own thermal colour is mixed into its picture. Illustrative: the ends are published, the ramp is not."""
    return float(np.clip((teq - CLASS_V) / (ULTRA_HOT - CLASS_V), 0, 1)) if np.isfinite(teq) else 0.0


def planet_colour(label, teq):
    """The class's colour (illustrative) tinted by temperature: Class IV planets darker and bluer (alkali absorption), Class V glow."""
    from matplotlib import colors
    base = np.array(colors.to_rgb(PLANET_COLOURS.get(label, '#808080')))
    if thermal_class(teq) == 'IV':
        base = 0.55 * base + 0.45 * np.array(colors.to_rgb('#2a3f7a'))
    elif thermal_class(teq) == 'V':
        base = 0.7 * base + 0.3 * np.array(colors.to_rgb('#4a4a5a'))
    return tuple(base)


def pm(value, err, tex=False):
    """'value +- err' with the error to one significant digit and the value to the same decimals; just the value without an error. `tex` gives \\pm for mathtext."""
    sign = r' \pm ' if tex else ' ± '
    if not (np.isfinite(err) and err > 0):
        return f'{value:.2f}'
    d = max(0, -int(np.floor(np.log10(err))))
    return f'{value:.{d}f}{sign}{err:.{d}f}'


def relation_radius(cls, mass_earth):
    """Radius (earth radii) of the class's mass-radius relation at `mass_earth`, the relation extended beyond its own segment."""
    t1 = TERRAN_TO_NEPTUNIAN[0]
    t2 = NEPTUNIAN_TO_JOVIAN[0] * M_JUP_IN_MEARTH
    r1 = TERRAN_C * t1 ** S_TERRAN
    r2 = r1 * (t2 / t1) ** S_NEPTUNIAN
    return {'Terran': TERRAN_C * mass_earth ** S_TERRAN, 'Neptunian': r1 * (mass_earth / t1) ** S_NEPTUNIAN,
            'Jovian': r2 * (mass_earth / t2) ** S_JOVIAN}[cls]


def radius_offsets(rp_earth, mass_earth, rp_err=np.nan):
    """{class: (radius - relation) / combined scatter} for the three classes: the log radius over the class's scatter and the radius error."""
    e = rp_err / rp_earth if np.isfinite(rp_err) and rp_earth > 0 else 0.0
    return {c: float(np.log(rp_earth / relation_radius(c, mass_earth)) / np.hypot(SCATTER[c], e)) for c in SCATTER}


def radius_look(label, rp_earth, mass_earth, rp_err=np.nan):
    """
    The class to draw a planet classed by mass as: the class whose mass-radius relation its radius is closest to, in scatters (the class
    itself unless the radius is plainly another's), so that a Saturn-mass giant is not drawn as an ice giant. The label stays the class by
    mass. Only for the plain classes; anything else, or a missing mass or radius, is drawn as its label.
    """
    if label not in SCATTER or not (np.isfinite(rp_earth) and rp_earth > 0 and np.isfinite(mass_earth) and mass_earth > 0):
        return label
    z = radius_offsets(rp_earth, mass_earth, rp_err)
    return min(z, key=lambda c: abs(z[c]))
