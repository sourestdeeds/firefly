"""
Planets whose archive row lacks an inclination or a semi-major axis (ADR 0035), measured on the cached NASA table.

    python -I missing_values.py <nasa.csv.gz>        (firefly/data/nasa.csv.gz of a run folder)

How many planets that Firefly could start from (a period and a mid-time) lack each value; how well the semi-major axis follows from Kepler's third law
and the inclination from the transit duration (Winn, arXiv:1001.2010, Eq. 14), checked against the planets that have both; and the spread of the archived
inclinations, which is the fallback when neither can be derived. Read-only. NOTE: many archived inclinations and semi-major axes are themselves derived this
way, so the agreement shows the consistency of the method with the archive, not an independent measurement.
"""
import sys

import numpy as np
import pandas as pd

RJ_RS = 71492000 / 6.957e8         # Jupiter radius over solar radius
AU_RS = 215.032                    # solar radii in an AU


def a_kepler(P, M):
    '''Semi-major axis in AU from the period P (days) and the stellar mass M (solar masses); the planet's mass is ignored.'''
    return (M * (P / 365.25) ** 2) ** (1 / 3)


def inc_from_duration(P, a_rs, k, t14_hours):
    '''(inclination in degrees, impact parameter) of a circular orbit from the total duration (Winn 2010, Eq. 14); NaN if no b exists.'''
    s = np.sin(np.pi * (t14_hours / 24.) / P)
    b2 = ((1 + k) ** 2 - (a_rs * s) ** 2) / (1 - s ** 2)
    b = np.sqrt(np.where(b2 > 0, b2, np.nan))
    return np.degrees(np.arccos(np.clip(b / a_rs, 0, 1))), b


def main(path):
    d = pd.read_csv(path, low_memory=False)
    start = d[d.pl_tranmid.notna() & d.pl_orbper.notna()]
    print(f'{len(d)} rows; {len(start)} with a period and a mid-time (what a fit can start from)')
    for c in ('pl_orbsmax', 'pl_orbincl', 'pl_radj', 'st_rad', 'st_mass', 'pl_trandur'):
        print(f'  missing {c:11}: {int(start[c].isna().sum()):5d} ({100 * start[c].isna().mean():4.1f}%)')
    four = start[start[['pl_orbincl', 'pl_orbsmax', 'pl_radj', 'st_rad']].isna().any(axis=1)]
    print(f'  lacking at least one of the inclination, a, the planet radius and the stellar radius: {len(four)}')
    have = d.dropna(subset=['pl_orbper', 'st_mass', 'pl_orbsmax'])
    r = a_kepler(have.pl_orbper, have.st_mass) / have.pl_orbsmax
    print(f'\na from Kepler\'s third law, {len(have)} planets with the archived a: derived/archived median {r.median():.4f}, 16th-84th {r.quantile(.16):.4f} '
          f'to {r.quantile(.84):.4f}; within 5% for {100 * (abs(r - 1) < .05).mean():.1f}%, within 20% for {100 * (abs(r - 1) < .20).mean():.1f}%')
    t = d.dropna(subset=['pl_orbper', 'st_mass', 'st_rad', 'pl_radj', 'pl_trandur', 'pl_orbincl'])
    t = t[(t.pl_trandur > 0) & (t.pl_orbper > 0)].copy()
    t['a_rs'] = a_kepler(t.pl_orbper, t.st_mass) * AU_RS / t.st_rad
    t['i_d'], _ = inc_from_duration(t.pl_orbper, t.a_rs, t.pl_radj * RJ_RS / t.st_rad, t.pl_trandur)
    ok = t.dropna(subset=['i_d'])
    e = ok.i_d - ok.pl_orbincl
    print(f'\ninclination from the duration, {len(t)} planets with all inputs, derivable for {len(ok)} ({len(t) - len(ok)} have no b: the duration is longer than a central transit)')
    print(f'  derived - archived: median {e.median():+.2f} deg, 16th-84th {e.quantile(.16):+.2f} to {e.quantile(.84):+.2f}, robust sd {1.4826 * np.median(abs(e - e.median())):.2f}; '
          f'within 1 deg {100 * (abs(e) < 1).mean():.1f}%, within 3 deg {100 * (abs(e) < 3).mean():.1f}%, beyond 10 deg {100 * (abs(e) > 10).mean():.1f}%')
    i = start.pl_orbincl.dropna()
    print(f'\narchived inclination of the {len(i)} planets that have one: median {i.median():.2f}, 16th-84th {i.quantile(.16):.2f} to {i.quantile(.84):.2f}, '
          f'robust sd {1.4826 * np.median(abs(i - i.median())):.2f}')
    for centre, width in ((88.7, 3.0), (88.7, 5.0)):
        inside = ((i >= centre - width) & (i <= 90)).mean()
        print(f'  share of them between {centre - width:.1f} and 90 deg (a Gaussian of {width:g} deg at {centre} deg, one sigma below, cut at 90): {100 * inside:.1f}%')
        inside = ((i >= centre - 2 * width) & (i <= 90)).mean()
        print(f'  share of them between {centre - 2 * width:.1f} and 90 deg (two sigma below): {100 * inside:.1f}%')
    miss = start[start.pl_orbincl.isna()]
    print(f'\nplanets that lack the inclination: {len(miss)}; with a stated duration {int(miss.pl_trandur.notna().sum())}; with a stellar mass and radius {int((miss.st_mass.notna() & miss.st_rad.notna()).sum())}; '
          f'with a planet radius {int(miss.pl_radj.notna().sum())}; with a: {int(miss.pl_orbsmax.notna().sum())}')
    missa = start[start.pl_orbsmax.isna()]
    print(f'planets that lack a: {len(missa)}; with a stellar mass: {int(missa.st_mass.notna().sum())}')


if __name__ == '__main__':
    main(sys.argv[1])
