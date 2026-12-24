"""
Which of MAST's targets are a planet's host star (ADR 0056).

MAST holds the name the observers wrote (HD-209458, GJ1214, HATP1, BD+01-316 for WASP-76), so the archive's name for the host finds only some of
its observations. They are found by position here, with the star moved to where it was on the date of the observation, and by name for those that were pointed off it, as HST spatial scans are.
"""
import math
import re
from dataclasses import dataclass

import numpy as np

from ..utils.retry import asked

# the archive's positions are at this epoch (measured in ADR 0056: 245 of 253 JWST targets are then within 2 arcsec of their star)
EPOCH = 2015.5
NEAR = 10.          # arcsec from the star at the date: the closest other star observed is at 11.3, and most pointings are within 2
NAMED = 60.         # arcsec, for a target with the host's name (HST scans start up to 27 away)
SEARCH = 90.        # arcsec round the archive's position that MAST is asked for: NAMED, and room for the motion


def host_name(exoplanet):
    '''
    WASP-39 b -> WASP-39 (drop a trailing planet letter). `exoplanet` is the planet name; returns the host name as a str.
    '''
    return re.sub(r'\s*[b-z]$', '', exoplanet.strip())


def plain(name):
    '''A star's name as it is compared: upper case, without spaces, hyphens and underscores.'''
    return re.sub(r'[\s_-]+', '', str(name)).upper()


def is_target_of(target, host):
    '''
    Whether a MAST target name is that of the star `host`: the same name, however it is spaced or hyphenated, followed by nothing or by anything but
    another digit. 'WASP-39b' and 'HAT-P-12MAIN' are targets of their stars; WASP-121 is not WASP-12.
    '''
    target, host = plain(target), plain(host)
    return bool(host) and target.startswith(host) and not target[len(host):][:1].isdigit()


@dataclass
class Star:
    '''A host star: its `name`, its position `ra` and `dec` (degrees, at EPOCH; None if the archive has none) and its proper motion (mas per year, `pmra` with the cos dec in it).'''
    name: str
    ra: float = None
    dec: float = None
    pmra: float = 0.
    pmdec: float = 0.

    @property
    def placed(self):
        '''True if the archive has a position for it.'''
        return self.ra is not None and self.dec is not None

    def separation(self, ra, dec, mjd):
        '''Arcsec from the star, where it was at `mjd`, to `ra` and `dec` (degrees; arrays or numbers).'''
        ra, dec, mjd = (np.asarray(v, float) for v in (ra, dec, mjd))
        years = 2000 + (mjd - 51544.5) / 365.25 - EPOCH
        years = np.where(np.isfinite(years), years, 0.)
        cosine = math.cos(math.radians(self.dec))
        east = (ra - self.ra + 180) % 360 - 180                       # across 0 h too
        return np.hypot(east * 3600 * cosine - self.pmra * years / 1000, (dec - self.dec) * 3600 - self.pmdec * years / 1000)

    def owns(self, table):
        '''
        Which rows of a MAST table (target_name, s_ra, s_dec, t_min) are observations of the star: within NEAR of where it was, or within NAMED and with its name. A row
        without a position is judged by its name, and so are all if the star has none. Returns a boolean array.
        '''
        named = np.array([is_target_of(target, self.name) for target in table['target_name']], bool)
        if not self.placed:
            return named
        away = self.separation(table['s_ra'], table['s_dec'], table['t_min'])
        return np.where(np.isfinite(away), (away <= NEAR) | (named & (away <= NAMED)), named).astype(bool)


def host_star(exoplanet):
    '''The Star of a planet from the NASA archive (loaded if needed): its name, and its position and motion where the archive has them.'''
    from ..prior import archive
    if archive.catalog.nasa is None:
        archive.catalog.load()
    star = Star(host_name(exoplanet))
    rows = archive.catalog.nasa[archive.catalog.nasa['pl_name'] == exoplanet].dropna(subset=['ra', 'dec'])
    if len(rows):
        row = rows.iloc[-1]
        star.ra, star.dec = float(row['ra']), float(row['dec'])
        # a table from before 0.45.0 has no motions until it is refreshed: the star is then taken as fixed
        star.pmra, star.pmdec = (float(v) if np.isfinite(v := row.get(name, np.nan)) else 0. for name in ('sy_pmra', 'sy_pmdec'))
    return star


def observations_of(star, query, **criteria):
    '''
    The rows MAST has of `star` for the `criteria` of `query` (astroquery's Observations.query_criteria), as a DataFrame with a new index; empty if there are none. MAST is asked for
    everything near the star, or, if the archive has no position for it, for the targets whose name begins with its name.
    '''
    if star.placed:
        found = asked(query, coordinates=f'{star.ra} {star.dec}', radius=f'{SEARCH} arcsec', **criteria)
    else:
        found = asked(query, target_name=f'{star.name}*', **criteria)
    table = found.to_pandas()
    if table.empty:
        return table
    return table[star.owns(table)].reset_index(drop=True)
