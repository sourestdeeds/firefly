"""
Build TransitFit priors for a planet from the exoplanet archives.

@author: Stephen Charles
"""
import os
import sys

import numpy as np
from natsort import natsorted
from pandas import DataFrame, Categorical, concat, to_numeric
from rich import print
from astropy import units as u
from tabulate import tabulate
from transitfit import calculate_logg

from . import archive as archives
from . import ephemeris_source
from .console import quiet, say
from .utils.constants import AU, R_JUP, R_SUN
from .utils.geometry import circular_twin, stretch

# An eccentricity under this many of its errors is not a detection (Lucy and Sweeney 1971, as quoted by
# Bonomo et al., arXiv:1704.00373, Sec. 3; ADR 0020).
ECC_SIGNIFICANCE = 2.45
# The result of a TESS-only fit is converted to the archive's eccentric orbit if e is that significant, does not look like a tide on the star (omega within TIDE_ANGLE degrees of 270 and e under TIDE_ECC)
# and a circle would put a/R* off by at least CIRCLE_COSTS (ADR 0066). The last three are Firefly's own numbers.
TIDE_ANGLE, TIDE_ECC, CIRCLE_COSTS = 30., 0.1, 0.03
# Archives whose eccentricity error is a measurement of the value beside it. 'org' gives none (and is frozen
# in 2019), 'all' would average the errors of different analyses, and the SPEARNET tables hold Firefly's own
# transit fits, which cannot measure e (ADRs 0020 and 0024).
ECC_ERROR_ARCHIVES = ('nasa', 'eu')


def estimate_t14(Rp, Rs, a, P):
    '''
    Estimate the total transit duration t14 in minutes for a central transit
    on a circular orbit, (Rp + Rs) / (pi a) x P. Returns it as a float.

    Parameters
    ----------
    Rp : float
        Planet radius in Jupiter radii (not Rp/R*).
    Rs : float
        Star radius in solar radii.
    a : float
        Semi-major axis in AU.
    P : float
        Orbital period in days.
    '''
    return (Rp * R_JUP + Rs * R_SUN)/(np.pi * a * AU) * P * 24 * 60


def _IQR(df, sigma=1):
    '''
    Mask outliers around a central quantile range; sigma 1 to 3 widens it.
    `df` is a pandas Series or DataFrame; returns it without the outliers.
    '''
    # Only keep IQR of data
    if sigma == 1:
        Q1 = df.quantile(0.45)
        Q3 = df.quantile(0.55)
    if sigma == 2:
        Q1 = df.quantile(0.35)
        Q3 = df.quantile(0.65)
    if sigma == 3:
        Q1 = df.quantile(0.25)
        Q3 = df.quantile(0.75)
    IQR = Q3 - Q1
    trueList = ~((df < (Q1 - 1.5 * IQR)) | (df > (Q3 + 1.5 * IQR)))
    return df[trueList]




def prior_value(value):
    '''
    A number of the priors table as text: 8 significant digits, but enough for a large value such as the
    reference time (2455304.6521, which 6 digits would round to the day). Text and blanks are left as they are.
    '''
    try:
        number = float(value)
    except (TypeError, ValueError):
        return '' if value is None else str(value)
    if number != number:
        return ''
    return f'{number:.8g}' if abs(number) < 1e5 else f'{number:.11g}'


def a_in_stellar_radii(repack):
    '''
    The line that says what the `a` prior (in AU) is in stellar radii, from the table's `a` and `host_r`
    (solar radii) rows, or '' if either is missing. TransitFit prints the same number as the mean of its
    own prior (11.735 for 0.04748 AU and 0.87 solar radii, read from a run's log).
    '''
    try:
        value = {row['Parameter']: row['Input A'] for _, row in repack.iterrows()}
        a, r = float(value['a']), float(value['host_r'])
        ratio = (a * u.AU / (r * u.R_sun)).decompose().value
        return f'a = {a:.5g} AU is a/R* = {ratio:.2f} for a host radius of {r:g} solar radii.'
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return ''


INCLINATION_FLOOR = 3.     # degrees
INCLINATION_ERRORS = 3.    # times the archive's stated error
INCLINATION_PRIORS = ('wide', 'scatter')
MASS_FLOOR, RADIUS_FLOOR = 0.05, 0.042     # systematic floors of a host's mass and radius, as fractions (Tayar et al. 2020, Eastman et al. 2022; ADR 0051)
A_WIDTH = 0.2                # the Gaussian width of the prior on a, as a fraction of its value (the original rule, no source)
# ADR 0035: an inclination the archive lacks. From the transit duration the width is the floor above; with no duration the
# population of archived inclinations (median 88.73 degrees; a Gaussian of 5 degrees at 88.7 covers 90% of them within one
# sigma below and 95.5% within two; validation/priors/missing_values_2026-12-16.txt).
INCLINATION_POPULATION = (88.7, 5.0)         # centre and width, degrees


def a_from_kepler(P, mass):
    '''
    Semi-major axis in AU from the period `P` (days) and the stellar mass (solar masses) by Kepler's third law, the planet's mass ignored
    (Winn, arXiv:1001.2010, Eq. 30 is the same law written for the stellar density). Returns a float.
    '''
    return float((mass * (P / 365.25) ** 2) ** (1 / 3))


def star_width(mass_error, radius_error, eccentricity=0.):
    '''
    The fractional width of a prior on a/R* that comes from the star (ADR 0051): Kepler's third law with the host's fractional `mass_error` and
    `radius_error`, neither taken as smaller than its published floor (nan counts as the floor), and in quadrature the `eccentricity` that a circular fit leaves
    out. Never more than A_WIDTH. Returns a float.
    '''
    known = lambda v: float(v) if np.isfinite(v) else 0.
    return float(min(np.sqrt((max(known(mass_error), MASS_FLOOR) / 3) ** 2 + max(known(radius_error), RADIUS_FLOOR) ** 2 + known(eccentricity) ** 2), A_WIDTH))


def inclination_from_duration(P, a_over_rstar, k, t14_hours):
    '''
    The inclination in degrees of a circular orbit from the total transit duration `t14_hours`, with period `P` (days), a/R* and
    k = Rp/R*: Winn (arXiv:1001.2010) Eq. 14, T = (P/pi) asin[(R*/a) sqrt((1+k)^2 - b^2) / sin i], solved for b (b^2 = ((1+k)^2 - A^2 s^2) / (1 - s^2)
    with A = a/R*, s = sin(pi T / P)) and then cos i = b / A. Returns NaN if there is no real b: the duration is longer than a central transit.
    '''
    s = np.sin(np.pi * (t14_hours / 24.) / P)
    b2 = ((1 + k) ** 2 - (a_over_rstar * s) ** 2) / (1 - s ** 2)
    if not (np.isfinite(b2) and b2 > 0):
        return float('nan')
    return float(np.degrees(np.arccos(min(np.sqrt(b2) / a_over_rstar, 1.))))


def inclination_width(error):
    '''
    The width in degrees of the Gaussian prior on the inclination under ADR 0026: three times the archive's stated
    error, but at least 3 degrees (the floor holds 94.9% of independent published solutions, and the stated errors
    alone hold 71% within 3 of them). `error` is the archive's error in degrees; None, nan or a value that is not
    positive gives the floor. Returns a float.
    '''
    try:
        error = float(error)
    except (TypeError, ValueError):
        return INCLINATION_FLOOR
    if not np.isfinite(error) or error <= 0:
        return INCLINATION_FLOOR
    return max(INCLINATION_ERRORS * error, INCLINATION_FLOOR)


def inclination_warning(fitted, centre, width):
    '''
    ADR 0026, criterion 3: a sentence if the fitted inclination lies more than two prior widths from the prior's
    centre (the prior was too narrow for this planet), else None. All three are in degrees.
    '''
    if not all(np.isfinite([fitted, centre, width])) or width <= 0:
        return None
    if abs(fitted - centre) > 2 * width:
        return (f'The fitted inclination {fitted:.2f} is {abs(fitted - centre) / width:.1f} prior widths '
                f'from the archive value {centre:.2f} (width {width:.2f}): the prior was too narrow for this planet.')
    return None


class PriorBuilder:
    '''
    One planet's priors. build() runs the steps in order: select the archive
    rows, read the values, fill the gaps, then make, save and print the table.
    '''

    def __init__(self, exoplanet, archive='eu', fit_ttv=False, catalog=None, fit_eccentricity=True,
                 inclination_prior='wide', a_prior_width=A_WIDTH, ephemeris='auto', transit_only=False):
        '''
        fit_ttv forces the SPEARNET archive. catalog defaults to the shared
        one. fit_eccentricity: see choose_orbit. inclination_prior is 'wide' (20% of the value) or 'scatter'
        (ADR 0026: see inclination_width); anything else raises ValueError. ephemeris: 'auto', 'exoclock' or 'nasa', whose
        period and mid-time the 'nasa' archive's priors start from (ADR 0025). transit_only: the fit has nothing but
        transits (a TESS-only run), so with fit_eccentricity=None e is never fitted: the orbit is circular (ADR 0039), and the
        result converted to the archive's where that is measured and matters (ADR 0066).
        '''
        if inclination_prior not in INCLINATION_PRIORS:
            raise ValueError(f"inclination_prior must be 'wide' or 'scatter', not {inclination_prior!r}.")
        if a_prior_width != 'star' and not (isinstance(a_prior_width, (int, float)) and 0 < a_prior_width <= 1):
            raise ValueError(f"a_prior_width must be 'star' or a fraction of a in (0, 1], not {a_prior_width!r}.")
        self.inclination_prior = inclination_prior
        self.a_prior_width = a_prior_width if a_prior_width == 'star' else float(a_prior_width)
        self.host_errors, self.archive_ecc = (np.nan, np.nan), 0.      # fractional errors of the host's mass and radius, and the archive's e (ADR 0051)
        self.fit_eccentricity = fit_eccentricity
        self.transit_only = transit_only
        self.eccentric = False
        self.orbit = None                 # the archive's eccentric orbit, where a circle is fitted in its place and converted (ADR 0066)
        self.ecc_note = ''
        self.ephemeris = ephemeris
        self.ephemeris_note = ''
        self.catalog = archives.catalog if catalog is None else catalog
        self.derived = []                  # what was derived because the archive lacks it, as sentences (ADR 0035)
        self.inc_source = 'archive'        # 'archive', 'duration' or 'population'
        self.exoplanet = exoplanet
        # TTV fits always use the SPEARNET results
        self.archive = 'spearnet' if fit_ttv == True else archive

    def match_name(self):
        '''Refresh the archives and replace the name with the closest match.'''
        self.catalog.refresh()
        self.catalog.load()
        highest, _ = self.catalog.search_all(self.exoplanet)
        self.exoplanet = highest[0]

    def _archive_list(self):
        '''
        The loaded frames in the order nasa, eu, org, oec, spearnet,
        uncoupled spearnet.
        '''
        c = self.catalog
        if c.nasa is None:
            c.load()
        if self.archive in ('org', 'all'):
            c.ensure_org()
        return [c.nasa, c.eu, c.org, c.oec, c.spearnet, c.spearnet_uncoupled]

    def _table(self):
        '''
        The chosen archive, indexed by planet name.

        Raises
        ------
        ValueError
            If the archive is not 'nasa', 'eu', 'org', 'spearnet' or 'all'.
        '''
        archive_list = self._archive_list()
        if self.archive == 'nasa':
            exo_archive = archive_list[0].set_index('pl_name')
        elif self.archive == 'eu':
            exo_archive = archive_list[1].set_index('pl_name')
        elif self.archive == 'org':
            exo_archive = archive_list[2].set_index('pl_name')
        elif self.archive == 'spearnet':
            exo_archive = archive_list[4].set_index('pl_name')
        elif self.archive != 'all':
            raise ValueError(f"Unknown archive {self.archive!r}; use 'nasa', 'eu', "
                             "'org', 'spearnet' or 'all'.")
        if self.archive == 'all':
            exo_archive = concat(archive_list)
            exo_archive = exo_archive[exo_archive['pl_name'].notna()]
            exo_archive['pl_name'] = \
                Categorical(exo_archive['pl_name'],
                            ordered=True,
                            categories=natsorted(exo_archive['pl_name'].unique()))
            exo_archive = exo_archive.sort_values('pl_name').set_index('pl_name') \
                          .drop(columns=['Archive', 'archive'], errors='ignore')
            exo_archive.to_csv('firefly/data/all.csv.gz')
        return exo_archive

    def select(self):
        '''Pick out the planet's rows and TIC ID.'''
        exo_archive = self._table()
        try:
            self.choice = exo_archive.loc[[self.exoplanet]]
        except KeyError:
            sys.exit('The chosen target is either spelt incorrectly, or does not '
                     f'exist in the {self.archive.upper()} archive.')
        try:
            self.tic = self.catalog.tic(self.exoplanet)
        except (IndexError, KeyError):
            # catalog.tic raises KeyError for a planet with no TIC id
            self.tic = 'N/A'
        if self.archive == 'spearnet':
            # Host star values for limb darkening come from the NASA archive
            exo_limb = self._archive_list()[0].set_index('pl_name')
            self.limb = exo_limb.loc[[self.exoplanet]].mean(numeric_only=True)

    def read_values(self):
        '''Take planet and star values from the selected rows.'''
        s = self.choice.iloc[0]
        self.t0 = s.loc['pl_tranmid']
        if self.archive == 'all':
            self.t0 = self.choice['pl_tranmid'].max()
            # the combined table holds numbers as objects, next to text
            numbers = self.choice.apply(to_numeric, errors='coerce').astype(float)
            self.t0 = numbers['pl_tranmid'].max()
            s = _IQR(numbers, sigma=3).mean()
        self.P = s.loc['pl_orbper']
        if self.archive == 'nasa':
            # ExoClock's ephemeris unless the user asked for NASA's or it has no entry (ADR 0025)
            default, _, self.ephemeris_note = ephemeris_source.candidates(self.exoplanet, self.catalog, self.ephemeris)
            if default is not None and default.source == 'ExoClock':
                self.t0, self.P = default.t0, default.P
        self.a = s.loc['pl_orbsmax']
        self.inc = s.loc['pl_orbincl']
        self.inc_err = s.get('pl_orbinclerr1', np.nan)
        self.w = s.loc['pl_orblper']
        if self.w < 0:                  # some archive rows run from -180 to 180; TransitFit takes |omega|, which would turn -80 into +80
            self.w += 360
        self.w_err = s.get('pl_orblpererr1', np.nan)
        self.ecc = s.loc['pl_orbeccen']
        # the error toward zero is the one that matters for 'is e above zero' (ADR 0024); the
        # upper error where there is no lower one (an older cache, exoplanet.eu)
        upper = s.get('pl_orbeccenerr1', np.nan)
        lower = abs(s.get('pl_orbeccenerr2', np.nan))
        self.ecc_err = lower if lower > 0 else upper
        self.archive_ecc = self.ecc
        self.host_errors = tuple(np.nanmax(np.abs([s.get(f'{n}err1', np.nan), s.get(f'{n}err2', np.nan), 0.])) / s.loc[n] for n in ('st_mass', 'st_rad'))
        self.ecc_lim = s.get('pl_orbeccenlim', np.nan)     # 1 upper limit, -1 lower limit (NASA only)
        self.rp = s.loc['pl_radj']
        self.rs = s.loc['st_rad']
        self.z = s.loc['st_met']
        self.zerr = s.loc['st_meterr1']
        self.ms = s.loc['st_mass']
        self.T = s.loc['st_teff']
        self.t14 = s.loc['pl_trandur'] * 60
        self.t14_given = bool(np.isfinite(self.t14) and self.t14 > 0)
        self.logg = s.loc['st_logg']
        if self.archive == 'nasa':
            self.sky = (s.loc['ra'], s.loc['dec'], s.loc['sy_dist'], s.loc['sy_tmag'])
        self._set_host()
        if self.archive == 'spearnet':
            self._read_spearnet(s)

    def _set_host(self):
        '''
        Host star values as (value, uncertainty) pairs for limb darkening.
        '''
        self.host_T = (self.T, self.T * 5e-2)
        self.host_z = (self.z, self.zerr)
        self.host_r = (self.rs, self.rs * 5e-2)
        self.host_logg = (self.logg, self.logg * 5e-2)

    def _read_spearnet(self, s):
        '''Replace the star values with NASA ones and estimate the duration.'''
        self.werr = s.loc['pl_orblpererr1']
        self.rs = self.limb.loc['st_rad']
        self.z = self.limb.loc['st_met']
        self.zerr = self.limb.loc['st_meterr1']
        self.ms = self.limb.loc['st_mass']
        self.T = self.limb.loc['st_teff']
        self.logg = self.limb.loc['st_logg']
        self._set_host()
        # pl_radj in this table holds the fitted Rp/R*, not a radius in Rjup
        rp_jup = self.rp * self.rs * R_SUN / R_JUP
        self.t14 = estimate_t14(rp_jup, self.rs, self.a, self.P)

    def fill_missing(self):
        '''Defaults and estimates for values the archive does not give.'''
        # omega is known if the archive gives one (not 0, the placeholder for none) and, if it gives exactly 90, also an
        # error: 18 of the 20 NASA rows with e above 0 and omega 90 have none, so that 90 is the default for 'unknown'
        self.w_known = bool(np.isfinite(self.w) and self.w != 0 and not (self.w == 90 and not np.isfinite(self.w_err)))
        if not self.w_known:
            self.w = 90
        if np.isnan(self.ecc):
            self.ecc = 0
        self.derive_geometry()
        if np.isnan(self.t14):
            self.t14 = estimate_t14(self.rp, self.rs, self.a, self.P)
        if np.isnan(self.logg):
            self.logg, err_logg = calculate_logg((self.ms, self.ms * 1e-2),
                                                 (self.rs, self.rs * 1e-2))
            self.host_logg = (self.logg, err_logg)
        if (np.isnan(self.zerr) and self.z != 0):
            self.host_z = (self.z, 0.05)
        if (np.isnan(self.z) or self.z == 0):
            self.host_z = (0, 0.05)

    def derive_geometry(self):
        '''
        ADR 0035: derive an `a` or an inclination the archive lacks, and only those. a comes from Kepler's third law (needs the stellar
        mass). The inclination comes from the archive's stated transit duration (Winn 2010, Eq. 14, circular orbit), or, with no duration or
        none that a central transit allows, from the population of archived inclinations. Sets self.inc_source ('duration' or 'population')
        and appends a sentence to self.derived for each. Nothing for the SPEARNET archive, whose rows hold fitted values and whose radius
        column is Rp/R*. What is still missing afterwards stays NaN, and the run stops at the priors prompt.
        '''
        if self.archive == 'spearnet':
            return
        if not np.isfinite(self.a) and np.isfinite(self.ms) and self.ms > 0 and np.isfinite(self.P) and self.P > 0:
            self.a = a_from_kepler(self.P, self.ms)
            self.derived.append(f"a = {self.a:.4g} AU from Kepler's third law (stellar mass {self.ms:.3g} solar masses, "
                                f'period {self.P:.7g} d; ADR 0035).')
        if np.isfinite(self.inc):
            return
        why = 'no transit duration'
        if self.t14_given:
            needed = (self.a, self.rp, self.rs, self.P)
            if all(np.isfinite(x) and x > 0 for x in needed):
                a_over_rstar = self.a * AU / (self.rs * R_SUN)
                k = self.rp * R_JUP / (self.rs * R_SUN)
                inc = inclination_from_duration(self.P, a_over_rstar, k, self.t14 / 60)
                if np.isfinite(inc):
                    self.inc, self.inc_source = inc, 'duration'
                    self.derived.append(f'Inclination {inc:.2f} degrees derived from the stated transit duration '
                                        f'({self.t14 / 60:.3g} h; Winn 2010, Eq. 14; ADR 0035), prior {INCLINATION_FLOOR:g} degrees wide.')
                    return
                why = 'a transit duration that is longer than a central transit allows'
            else:
                why = 'too few values (a, the radii, the period) to use the transit duration'
        self.inc, self.inc_source = INCLINATION_POPULATION[0], 'population'
        self.derived.append(f'Inclination {self.inc:g} degrees from the population of archived inclinations '
                            f'({INCLINATION_POPULATION[1]:g} degrees wide; ADR 0035): the archive has no inclination and {why}.')

    def choose_orbit(self):
        '''
        Whether the orbit is fitted as eccentric (ADR 0020), by fit_eccentricity:
        True keeps the archive's e and omega, False makes the orbit circular, and
        None makes it circular when the archive's eccentricity is under
        ECC_SIGNIFICANCE times its error. With no error to test, the archive's
        values are kept. In a fit of transits alone None never fits it: see `archive_orbit`.
        Sets ecc to 0 and w to 90 for a circular orbit, `orbit` where the result is to be converted to the archive's, and
        ecc_note to the line that says what was done and why ('' if there was
        nothing to decide).
        '''
        e, error = self.ecc, self.ecc_err
        self.eccentric = e != 0 and self.w_known      # as the archive has it
        if self.fit_eccentricity is True or not self.eccentric:
            return                               # as asked, or circular already
        limit = self.archive == 'nasa' and self.ecc_lim in (1, -1)
        adr = 'ADR 0020'
        if self.fit_eccentricity is None and self.transit_only:
            factor, reason = self.archive_orbit()
            if not reason:
                self.orbit = dict(ecc=float(e), ecc_err=float(error), w=float(self.w), w_err=float(self.w_err) if self.w_err > 0 else 0., g=float(factor))
                size = f'{abs(factor - 1):.0%} too {"large" if factor > 1 else "small"}'
                self.ecc_note = (f"Eccentric orbit: the archive's e = {e:.3g} +- {error:.2g} and w = {self.w:.0f} degrees would make the a/R* of a circle {size}. The circular orbit with the same transit "
                                 "is fitted, and its a/R* and inclination are converted at the end (ADR 0066). fit_eccentricity=False leaves it a circle.")
                self.ecc, self.w, self.w_known = 0, 90, False
                return
            adr = 'ADR 0039, 0066'
        elif self.fit_eccentricity is False:
            reason = 'because fit_eccentricity=False'
        elif limit and self.ecc_lim == 1:
            reason = 'because the archive gives it as an upper limit, so not a detection'
        elif limit:
            self.ecc_note = (f'Eccentricity fitted: the archive gives e = {e:.3g} as a lower limit (ADR 0024).')
            return
        elif self.archive not in ECC_ERROR_ARCHIVES:
            self.ecc_note = (f"Eccentricity fitted: the '{self.archive}' archive has no measured "
                             'eccentricity error to test e against (ADR 0020).')
            return
        elif not error > 0:                      # missing (NaN) or zero
            self.ecc_note = (f'Eccentricity fitted: the archive gives e = {e:.3g} with no error to test '
                             'it against (ADR 0020).')
            return
        elif e >= ECC_SIGNIFICANCE * error:
            self.ecc_note = (f"Eccentricity fitted: the archive's e = {e:.3g} +- {error:.2g} is at least "
                             f'{ECC_SIGNIFICANCE} times its error (ADR 0020).')
            return
        else:
            reason = (f"because the archive's e = {e:.3g} +- {error:.2g} is under {ECC_SIGNIFICANCE} "
                      'times its error, so not a detection')
        self.ecc, self.w, self.w_known = 0, 90, False
        self.ecc_note = (f'Eccentricity fixed at 0 {reason} ({adr}). The uncertainties assume a '
                         'circular orbit.')
        if self.fit_eccentricity is None:
            self.ecc_note += ' fit_eccentricity=True fits it.'

    def archive_orbit(self):
        '''
        Whether the result of a fit of transits alone should be converted to the archive's e and omega (ADR 0066), as (g, reason): g = (1 + e sin w) / sqrt(1 - e^2) is what a circular fit
        multiplies a/R* by, and `reason` is '' if it should, else the words for why the orbit is a circle.
        '''
        e, error, w = self.ecc, self.ecc_err, self.w
        g = float(stretch(e, w)) if 0 <= e < 1 else np.nan
        why = 'because a fit of transits alone cannot measure it'
        if self.archive != 'nasa' or self.ecc_lim in (1, -1) or not error > 0 or not e >= ECC_SIGNIFICANCE * error or not np.isfinite(g):
            return g, f'{why} and the archive has no significant value'
        if abs((w - 270 + 180) % 360 - 180) < TIDE_ANGLE and e < TIDE_ECC:
            return g, f"{why} and the archive's e = {e:.3g} at w = {w:.0f} degrees looks like a tide on the star"
        if abs(g - 1) < CIRCLE_COSTS:
            return g, f"{why} and with the archive's e = {e:.3g} a circle changes a/R* by only {abs(g - 1):.1%}"
        return g, ''

    def _inc_width(self):
        '''
        Prior width on the inclination in degrees: 20% of the value ('wide', the original rule, which has no
        source) or inclination_width() of the archive's error ('scatter', ADR 0026).
        '''
        if self.inc_source == 'duration':
            return INCLINATION_FLOOR                      # ADR 0035
        if self.inc_source == 'population':
            return INCLINATION_POPULATION[1]
        if self.inclination_prior == 'scatter':
            return inclination_width(self.inc_err)
        return self.inc * 2e-1

    def _inc_source(self):
        '''Where the 'scatter' inclination width came from, as words: no error, the floor or three errors.'''
        error = self.inc_err
        if not (np.isfinite(error) and error > 0):
            return f'the archive states no error, so the {INCLINATION_FLOOR:g} degree floor'
        if INCLINATION_ERRORS * error <= INCLINATION_FLOOR:
            return (f'{INCLINATION_ERRORS:g} x the archive error {error:.3g} is below the {INCLINATION_FLOOR:g} '
                    'degree floor, so the floor')
        return f'{INCLINATION_ERRORS:g} x the archive error {error:.3g}'

    def _w_width(self):
        '''
        Prior width on the argument of periastron; empty when it is fixed.
        '''
        w = self.w
        if not self.w_known or self.ecc == 0:
            return ''
        if 180 < w < 270:
            return (360 - np.abs(w)) / 2
        if 270 <= w < 360:
            return 360 - np.abs(w)
        return self.werr if self.archive == 'spearnet' else w * 0.5

    def _a_prior(self, a, circular):
        '''(centre, width) in AU of the Gaussian prior on the semi-major axis: the archive's `a` and a share of it, or from the star (ADR 0051).'''
        if self.a_prior_width != 'star':
            return a, a * self.a_prior_width
        width = star_width(*self.host_errors, self.archive_ecc if circular else 0.)
        centre = a_from_kepler(self.P, self.ms) if np.isfinite(self.ms) and self.ms > 0 else a
        return centre, centre * width

    def _fit_rows(self):
        '''[parameter, distribution, input A, input B, filter] for TransitFit.'''
        spearnet = self.archive == 'spearnet'
        P, a, i, w, ecc, rp = self.P, self.a, self.inc, self.w, self.ecc, self.rp
        radius_const = 0.1027626851
        circular = ecc == 0 or not self.w_known
        centre, width = self._a_prior(a, circular and not self.orbit)
        if self.orbit:                  # the circular orbit with the same transit, with the same share as its width
            i = float(circular_twin(1., i, self.orbit['ecc'], self.orbit['w'])[1])
            centre, width = centre * self.orbit['g'], width * self.orbit['g']
        return [
            ['P', 'fixed' if spearnet else 'gaussian', P,
             '' if spearnet else P * 1e-3, ''],
            ['t0', 'gaussian', self.t0, 7e-3, ''],
            ['a', 'gaussian', centre, width, ''],
            ['inc', 'gaussian', i, self._inc_width(), ''],
            ['w', 'fixed' if circular else 'gaussian',
             90 if circular else w, self._w_width(), ''],
            ['ecc', 'fixed' if circular else 'gaussian',
             0 if circular else ecc, '' if circular else ecc * 0.5, ''],
            ['rp', 'uniform',
             0.5 * rp if spearnet else (0.5 * radius_const * rp / self.rs),
             1.5 * rp if spearnet else (1.5 * radius_const * rp / self.rs), 0]]

    def save(self):
        '''Write the TransitFit priors file, keeping one that already exists.'''
        table = DataFrame(self.rows, columns=['Parameter', 'Distribution',
                                              'Input_A', 'Input_B', 'Filter'])
        path = f'firefly/{self.exoplanet}/{self.exoplanet} Priors.csv'
        if not os.path.exists(path):
            table.to_csv(path, index=False, header=True)
            return
        # the file exists and the fit reads it as it is
        if self.ephemeris_note.startswith('Ephemeris from ExoClock'):
            # its period and t0 are its own, and the curves are cut on the ephemeris chosen here (ADR 0025)
            self.ephemeris_note += (f' {path} already exists and is used as it is, with its own period and t0; '
                                    'delete the file to start from ExoClock.')
        if self.fit_eccentricity is not True and self.eccentric:
            self.orbit = None                   # its priors are not known to be those of the circular twin
            self.ecc_note = (f'{path} already exists and is used as it is, with its own eccentricity: '
                             'fit_eccentricity and the significance test (ADR 0020) are not applied. '
                             'Delete the file to have it rebuilt.')

    def summary(self):
        '''
        The priors plus t14 and the host star, for printing. Returns a
        DataFrame with columns Parameter, Distribution, Input A, Input B and
        Filter.
        '''
        rows = self._fit_rows() + [
            ['t14', '', self.t14, '', ''],
            ['host_T', '', self.host_T[0], self.host_T[1], ''],
            ['host_z', '', self.host_z[0], self.host_z[1], ''],
            ['host_r', '', self.host_r[0], self.host_r[1], ''],
            ['host_logg', '', self.host_logg[0], self.host_logg[1], '']]
        return DataFrame(rows, columns=['Parameter', 'Distribution',
                                        'Input A', 'Input B', 'Filter'])

    def report(self, repack):
        '''
        Print where the priors came from, and the table. `repack` is the
        DataFrame from summary. Returns nothing.
        '''
        source = ('NASA, EU, OEC and ORG Archives' if self.archive == 'all'
                  else f'{self.archive.upper()} Archive')
        print(f'\nPriors generated from the {source} for {self.exoplanet} ({self.tic}).\n')
        shown = repack.copy()
        for column in ('Input A', 'Input B'):
            shown[column] = [prior_value(v) for v in shown[column]]
        say(tabulate(shown, tablefmt='psql', showindex=False, headers='keys', disable_numparse=True,
                     colalign=('left', 'left', 'right', 'right', 'right')))
        in_stellar_radii = a_in_stellar_radii(repack)
        if in_stellar_radii:
            say(in_stellar_radii)
        for sentence in self.derived:
            say(sentence)
        if self.ephemeris_note:
            say(self.ephemeris_note)
        if self.ecc_note:
            say(self.ecc_note)
        if self.a_prior_width == 'star':
            circular = self.ecc == 0 or not self.w_known
            centre, width = self._a_prior(self.a, circular)
            errors = [max(e if np.isfinite(e) else 0., floor) for e, floor in zip(self.host_errors, (MASS_FLOOR, RADIUS_FLOOR))]
            left_out = f'; e = {self.archive_ecc:.3g} left out by a circular orbit' if circular and self.archive_ecc > 0 else ''
            say(f"a prior from the star: a = {centre:.4g} AU +- {width / centre:.1%} (Kepler's third law; mass {self.ms:.3g} +- {errors[0]:.1%}, "
                f'radius {self.rs:.3g} +- {errors[1]:.1%}{left_out}; ADR 0051).')
        elif self.a_prior_width != A_WIDTH:
            say(f'a prior width {self.a_prior_width:.0%} of its value (default {A_WIDTH:.0%}): about {3 * self.a_prior_width:.0%} on the stellar density.')
        if self.inclination_prior == 'scatter':
            say(f'Inclination prior width {self._inc_width():.2f} degrees (ADR 0026): {self._inc_source()}.')

    def archive_values(self):
        '''
        What the archive says of the fitted geometry, for the Results block (ADR 0038): a/R*, the inclination and Rp/R*, each as
        (value, error or None), and only a value that came from the archive: not one derived for a missing value (ADR 0035). The
        inclination's error is the archive's own, where it has one. Returns a dict, empty if the host radius is missing.
        '''
        out = {}
        try:
            if np.isfinite(self.a) and np.isfinite(self.rs) and self.rs > 0 and not any(s.startswith('a = ') for s in self.derived):
                out['a/R*'] = (float(self.a * AU / (self.rs * R_SUN)), None)
            if np.isfinite(self.inc) and self.inc_source == 'archive':
                err = self.inc_err if np.isfinite(self.inc_err) and self.inc_err > 0 else None
                out['inc'] = (float(self.inc), float(err) if err is not None else None)
            if np.isfinite(self.rp) and self.rp > 0:
                # the radius column is Rp/R* in the SPEARNET tables and the planet's radius in Jupiter radii in the others
                if self.archive == 'spearnet':
                    out['Rp/R*'] = (float(self.rp), None)
                elif np.isfinite(self.rs) and self.rs > 0:
                    out['Rp/R*'] = (float(self.rp * R_JUP / (self.rs * R_SUN)), None)
        except (TypeError, ValueError):
            pass
        return out

    def build(self, save=False):
        '''
        Run every step and print the result. If `save` is True the priors file
        is written (see save). Returns the summary DataFrame (see summary).
        '''
        self.select()
        self.read_values()
        self.fill_missing()
        self.choose_orbit()
        self.rows = self._fit_rows()
        if save == True:
            self.save()
        repack = self.summary()
        repack.attrs['archive_values'] = self.archive_values()
        repack.attrs['orbit'] = self.orbit
        repack.attrs['archive_name'] = 'archive' if self.archive == 'all' else self.archive.upper()
        self.report(repack)
        return repack


@quiet
def priors(exoplanet, archive='eu', save=False, user=True, fit_ttv=False,
           fit_eccentricity=True, inclination_prior='wide', a_prior_width=A_WIDTH, ephemeris='auto', transit_only=False):
    '''
    Print the priors Firefly would use for a planet, from the exoplanet archives.

        >>> from firefly import priors
        >>> priors('wasp43b', archive='nasa')

    Parameters
    ----------
    exoplanet : str
        Planet name; with user=True it is matched to the closest archive name.
    archive : {'eu', 'nasa', 'org', 'all', 'spearnet'}
        'all' is the mean of all archives with outliers removed.
    save : bool
        Write firefly/<planet>/<planet> Priors.csv, unless it already exists. The
        folder must exist.
    user : bool
        True for interactive use: refresh and load the archives, print, and return
        None. False is used by the pipeline.
    fit_ttv : bool
        Use the 'spearnet' archive whatever `archive` says.
    fit_eccentricity : bool or None
        True (default) keeps the archive's e and omega priors, False fixes a
        circular orbit, None fixes it when the archive's e is not significant
        (ADR 0020).
    a_prior_width : float or 'star'
        The Gaussian width of the prior on the semi-major axis as a fraction of the archive value (default 0.2); 'star' takes centre and width from the host (ADR 0051). The density of the host goes as
        the cube of a/R*, so 0.05 is about 15% on the density (ADR 0026, second reading).
    inclination_prior : {'wide', 'scatter'}
        'wide' (default) is a Gaussian 20% of the value wide. 'scatter' is the
        larger of three times the archive's error and 3 degrees (ADR 0026).
    ephemeris : {'auto', 'exoclock', 'nasa'}
        Whose period and mid-time the 'nasa' archive's priors start from: 'auto' (default) is ExoClock's where it has
        the planet and NASA's otherwise (ADR 0025), 'nasa' is NASA's only. The other archives are not affected.
    transit_only : bool
        True for a fit of transits alone (what a TESS-only run passes): with fit_eccentricity=None the orbit is then circular
        whatever the archive gives (ADR 0039). False (default) leaves the rule of ADR 0020.

    Returns
    -------
    None if user is True. Otherwise (host_T, host_z, host_r, host_logg, t0, P,
    t14, summary table), the host values as (value, uncertainty) pairs and t14 in
    minutes; for the 'nasa' archive also (ra, dec, distance, TESS magnitude).
    '''
    builder = PriorBuilder(exoplanet, archive=archive, fit_ttv=fit_ttv,
                           fit_eccentricity=fit_eccentricity, inclination_prior=inclination_prior,
                           a_prior_width=a_prior_width, ephemeris=ephemeris, transit_only=transit_only)
    if user == True:
        builder.match_name()
    repack = builder.build(save=save)
    if user == False:
        result = (builder.host_T, builder.host_z, builder.host_r, builder.host_logg,
                  builder.t0, builder.P, builder.t14, repack)
        if builder.archive == 'nasa':
            result += builder.sky
        return result
