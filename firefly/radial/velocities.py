"""
`velocities('<planet>')`: a planet's public radial velocities, fitted by themselves (ADR 0067).

It says how fast the planet moves its star (K), whether the orbit is eccentric, and what that makes of the planet's gravity, mass and density. No transit fit uses any of it.
"""
import html
import json
import os
import signal
import subprocess
import sys
import tempfile
from urllib.parse import quote

import numpy as np
import pandas as pd

from ..prior import archive
from ..console import quiet, say, stage, waiting
from ..console.messages import match_line
from ..console.results_block import value
from ..prior.ephemeris_source import candidates, measured_error
from ..missions.targets import host_name, host_star
from ..utils.star import MASS_FLOOR, RADIUS_FLOOR
from ..utils.constants import AU, R_JUP, R_SUN
from ..utils.jsonable import finite
from ..utils.text import plural
from . import orbit
from .sources import _cached, choose, find_all, split_upgrades

SIGNIFICANT = 2.45              # e over its error (Lucy and Sweeney 1971, as quoted by Bonomo et al. 2017)
LN_BAYES = np.log(20)           # Bonomo et al. 2017
TIDE_ANGLE, TIDE_FACTOR = 30., 2.   # degrees from 270, and how far Arras et al.'s amplitude can be off
CIRCULAR = 0.1                  # the 95% limit on e under which an orbit that is not eccentric is called circular
MIN_VELOCITIES, MIN_NIGHTS = 30, 8  # for e to be judged
MIN_TO_FIT = 10                 # velocities for a fit at all
MIN_EACH = 3                    # velocities of an instrument, which has a zero point and a jitter of its own
MAX_OTHERS = 3
IN_TRANSIT = 0.55               # of the duration, either side of the transit: the Rossiter-McLaughlin effect is not modelled
CLOCK = 69.2 / 86400            # d, TDB less UTC: few sources say which they use
LIGHT_TRAVEL = 499. / 86400     # d, the most a time without the light-travel correction can be off
G_JUP, G_SUN = 1.26686534e17, 1.32712440e20     # m^3/s^2
M_JUP, JUP_IN_SUN, JUP_IN_EARTH = 1.89813e27, G_JUP / G_SUN, 317.83
TIMEOUT = 3600                  # s


class FitFailed(RuntimeError):
    '''The process of the fit ended without a result.'''


def number(row, name):
    '''A column of an archive row as a float, NaN if it is missing or empty.'''
    try:
        return float(row.get(name, np.nan))
    except (TypeError, ValueError):
        return np.nan


def amplitude(mass, P, star):
    '''K in m/s of a planet of `mass` (Jupiter masses) with the period `P` (days) round a star of `star` solar masses on a circular orbit seen edge on.'''
    return (2 * np.pi * G_SUN / (P * 86400)) ** (1 / 3) * mass * JUP_IN_SUN / (star + mass * JUP_IN_SUN) ** (2 / 3)


def planet_mass(K, P, star, e, sini):
    '''The mass in Jupiter masses from K (the inverse of `amplitude`; arrays).'''
    mass = np.zeros_like(K)
    for _ in range(20):
        mass = K * np.sqrt(1 - e ** 2) / sini * (star + mass * JUP_IN_SUN) ** (2 / 3) / (2 * np.pi * G_SUN / (P * 86400)) ** (1 / 3) / JUP_IN_SUN
    return mass


def tidal_amplitude(mass, star, radius, P):
    '''The velocity (m/s) of the tide a planet raises on its star, Arras et al. 2012 (arXiv:1107.6005), Eq. 17 seen edge on: right to about a factor of 2.'''
    return 1.13 * mass / (star * (star + mass * JUP_IN_SUN)) * radius ** 4 / P ** 3


def gravity(K, P, e, a, k, inc):
    '''The planet's surface gravity in m/s^2, Southworth, Wheatley and Sams 2007 (arXiv:0704.1570), Eq. 4: from a/R*, Rp/R* and the inclination (degrees), with nothing known of the star.'''
    return 2 * np.pi / (P * 86400) * np.sqrt(1 - e ** 2) * K / ((k / a) ** 2 * np.sin(np.radians(inc)))


def geometry(planet):
    '''
    One paper's a/R*, Rp/R* and inclination for `planet` from NASA's table of publications: its default row if that has all three with errors, otherwise the newest that has. Returns a dict (a, a_err, k,
    k_err, inc, inc_err, reference), or None if no row has them or the archive does not answer.
    '''
    columns = 'default_flag,pl_ratdor,pl_ratdorerr1,pl_ratdorerr2,pl_ratror,pl_ratrorerr1,pl_ratrorerr2,pl_orbincl,pl_orbinclerr1,pl_orbinclerr2,pl_pubdate,pl_refname'
    url = f"{archive._NASA_TAP}{columns}+from+ps+where+pl_name='{quote(planet)}'&format=csv"
    try:
        table = pd.read_csv(_cached(os.path.join('geometry', f"{planet.replace(' ', '_')}.csv"), url, days=archive.ARCHIVE_MAX_AGE))
        out = pd.DataFrame({'default': table['default_flag'], 'published': table['pl_pubdate'].astype(str), 'reference': table['pl_refname'].astype(str).str.replace(r'<[^>]*>', '', regex=True).map(html.unescape).str.strip()})
        for name, column in ('a', 'pl_ratdor'), ('k', 'pl_ratror'), ('inc', 'pl_orbincl'):
            out[name] = pd.to_numeric(table[column], errors='coerce')
            out[f'{name}_err'] = table[[f'{column}err1', f'{column}err2']].apply(pd.to_numeric, errors='coerce').abs().mean(axis=1)
    except Exception as e:
        say(f'Unable to read the transit parameters from the NASA archive ({type(e).__name__}: {e}), so the gravity is not calculated.')
        return None
    rows = out[(out[['a', 'a_err', 'k', 'k_err', 'inc', 'inc_err']] > 0).all(axis=1)]
    if not len(rows):
        return None
    best = rows[rows['default'] == 1] if (rows['default'] == 1).any() else rows.sort_values('published', ascending=False)
    return {k: v for k, v in best.iloc[0].to_dict().items() if k not in ('default', 'published')}


def other_planets(planet, catalog, t, s, star):
    '''
    The planets of the same star that the velocities could show: (a list of (period, transit time or nan, harmonics) for the orbit fit, their names, a list of sentences on those that keep `e` from being judged). A planet
    whose mass or period the archive does not have is not counted, and one with a period longer than the velocities span is left to the trend.
    '''
    rows = catalog.nasa[catalog.nasa['pl_name'].map(host_name) == host_name(planet)].drop_duplicates('pl_name')
    span, found, problems = np.ptp(t), [], []
    for _, row in rows[rows['pl_name'] != planet].iterrows():
        P, mass = number(row, 'pl_orbper'), number(row, 'pl_bmassj')
        if not (P > 0 and mass > 0 and star > 0) or P > span:
            continue
        K = amplitude(mass, P, star)
        if K < 3 * np.median(s) * np.sqrt(2 / len(t)):
            continue
        drift = number(row, 'pl_orbpererr1') / P * span / P         # orbits by which the archive's period can be out of step over the velocities
        if drift > 0.1:
            problems.append(f"{row['pl_name']} cannot be removed: its period is not known well enough")
            continue
        ephemeris = candidates(row['pl_name'], catalog)[0]
        middle = np.median(t)
        known = ephemeris is not None and measured_error(ephemeris, middle) / 1440 < 0.02 * P
        found.append((K, row['pl_name'], (P, ephemeris.nearest(middle)[0] if known else np.nan, 2 if number(row, 'pl_orbeccen') > 0.1 else 1)))
    found.sort(key=lambda item: -item[0])
    if len(found) > MAX_OTHERS:
        problems.append(f'{len(found)} other planets can be seen in the velocities, and {MAX_OTHERS} are removed')
    return [f[2] for f in found[:MAX_OTHERS]], [f[1] for f in found[:MAX_OTHERS]], problems


def duration(row, P):
    '''The transit's duration in days: the archive's, or that of a central transit from the archive's orbit and star, or 0.1 of the period.'''
    hours = number(row, 'pl_trandur')
    if hours > 0:
        return hours / 24
    a = number(row, 'pl_orbsmax') * AU / (number(row, 'st_rad') * R_SUN)
    return P / np.pi * np.arcsin(min(1.1 / a, 1.)) if a > 1 else 0.1 * P


def usable(sets, P, Tc, T14):
    '''
    The sets without the velocities within the transit, without those in plain Julian dates where the missing light-travel time could move a velocity by more than half its error, and without instruments that have
    fewer than MIN_EACH left. Returns (sets, a list of sentences).
    '''
    kept, notes, during = [], [], 0
    for one in sets:
        phase = (one.t - Tc + P / 2) % P - P / 2
        out = np.abs(phase) > IN_TRANSIT * T14
        during += int((~out).sum())
        one = one.where(out)
        if len(one) and one.frame == 'JD':
            low, high = np.percentile(one.v, [5, 95])
            moved = np.pi * (high - low) / P * LIGHT_TRAVEL             # 2 pi K / P times the delay
            if moved > 0.5 * np.median(one.s):
                notes.append(f'Left out {one.describe()}, as its times are in plain Julian dates, which could change a velocity by {moved:.0f} m/s.')
                continue
        if len(one) < MIN_EACH:
            if len(one):
                notes.append(f'Left out {one.describe()}, as it has too few velocities to determine its zero point and noise.')
            continue
        kept.append(one)
    if during:
        notes.insert(0, f'Left out {plural(during, "velocity", "velocities")} measured during a transit, as the Rossiter-McLaughlin effect is not included in the model.')
    return kept, notes


def fit_apart(job, nlive, seed):
    '''Fit the orbit in a process of its own (`orbit.py` as a script) and return its results as a dict. Raises FitFailed, saying how it ended, if there are none.'''
    with tempfile.TemporaryDirectory() as folder:
        given, result = os.path.join(folder, 'job.npz'), os.path.join(folder, 'result.npz')
        np.savez(given, nlive=nlive, seed=seed, **job)
        one_thread = {f'{name}_NUM_THREADS': '1' for name in ('OMP', 'OPENBLAS', 'MKL')} | {'VECLIB_MAXIMUM_THREADS': '1'}
        try:
            done = subprocess.run([sys.executable, orbit.__file__, given, result], capture_output=True, text=True, timeout=TIMEOUT, env={**os.environ, **one_thread})
        except subprocess.TimeoutExpired:
            raise FitFailed(f'it took more than {TIMEOUT / 60:.0f} minutes') from None
        if done.returncode or not os.path.exists(result):
            if done.returncode < 0:
                raise FitFailed(f'its process was ended by {signal.Signals(-done.returncode).name}')
            raise FitFailed((done.stderr.strip().splitlines() or ['it left no result'])[-1])
        with np.load(result) as z:
            return {k: z[k] for k in z.files}


def spread(x):
    '''(median, half the width of the central 68%) of draws.'''
    low, middle, high = np.percentile(x, [15.87, 50, 84.13])
    return float(middle), float((high - low) / 2)


def direction(w):
    '''(mean, spread) in degrees of angles in radians, the mean from 0 to 360.'''
    mean = np.angle(np.exp(1j * np.asarray(w)).mean())
    return float(np.degrees(mean) % 360), float(np.degrees(np.std(np.angle(np.exp(1j * (np.asarray(w) - mean))))))


def judge(K, e, w, ln_bayes, tide, n, n_nights, problems=()):
    '''
    Whether the orbit counts as eccentric (the rule of ADR 0067, fixed before it was scored). `K`, `e` and `w` (radians) are draws of the eccentric fit, `ln_bayes` its ln evidence less the circular one's, `tide` the expected tidal
    amplitude in m/s (NaN if the star is not known: any amplitude is then possible), `n` and `n_nights` the velocities and nights. Returns (grade, why, conditions): 'eccentric', 'circular', 'not determined' or 'not judged'.
    '''
    middle, error = spread(e)
    angle, _ = direction(w)
    limit = float(np.percentile(e, 95))
    size = middle * spread(K)[0]
    like_tide = abs(angle - 270) < TIDE_ANGLE and (size < TIDE_FACTOR * tide if np.isfinite(tide) else middle < CIRCULAR)
    conditions = dict(e_over_error=middle / error, needed=SIGNIFICANT, ln_bayes=float(ln_bayes), ln_bayes_needed=float(LN_BAYES), looks_like_a_tide=bool(like_tide), e_times_K=size, tidal_amplitude=float(tide),
                      velocities=int(n), nights=int(n_nights))
    few = [f'{n} velocities outside the transit, under {MIN_VELOCITIES}'] * (n < MIN_VELOCITIES) + [f'{n_nights} nights, under {MIN_NIGHTS}'] * (n_nights < MIN_NIGHTS) + list(problems)
    if few:
        return 'not judged', '; '.join(few), conditions
    significant, preferred = middle >= SIGNIFICANT * error, ln_bayes >= LN_BAYES
    numbers = f'e is {middle / error:.1f} times its error and the ln evidence {ln_bayes:+.1f} (needed: {SIGNIFICANT} and {LN_BAYES:.1f})'
    if significant and preferred and not like_tide:
        return 'eccentric', numbers, conditions
    if significant and preferred:
        return 'circular', f'{numbers}, but w is {angle:.0f} degrees and e K {size:.1f} m/s, as the tide on the star would make it (about {tide:.0f} m/s)', conditions
    if limit < CIRCULAR:
        return 'circular', f'{numbers}; e is under {limit:.2g} (95%)', conditions
    return 'not determined', f'{numbers}; e is only known to be under {limit:.2g} (95%)', conditions


def derived(K, e, P, shape, row, seed):
    '''Gravity, mass and density from draws of K and e: a dict of (value, error), with what each rests on. `shape` is `geometry`'s answer or None. The star's errors are not taken as smaller than the floors of ADR 0051.'''
    rng = np.random.default_rng(seed)
    draw = lambda middle, error: rng.normal(middle, error, len(K))
    out = {}
    if shape:
        a, k, inc = draw(shape['a'], shape['a_err']), draw(shape['k'], shape['k_err']), np.minimum(draw(shape['inc'], shape['inc_err']), 90.)
        out['gravity'] = spread(gravity(K, P, e, a, k, inc))
        out['log_g'] = spread(np.log10(np.maximum(100 * gravity(K, P, e, a, k, inc), 1e-3)))
    else:
        inc = np.full(len(K), number(row, 'pl_orbincl'))
    star, size = number(row, 'st_mass'), number(row, 'st_rad')
    floor = lambda name, value_, least: max(np.nan_to_num(abs(number(row, name)) / value_), least)
    if star > 0:
        known = np.isfinite(inc).all()
        mass = planet_mass(K, P, np.maximum(draw(star, star * floor('st_masserr1', star, MASS_FLOOR)), 0.05 * star), e, np.sin(np.radians(inc)) if known else 1.)
        out['mass' if known else 'mass_sin_i'] = spread(mass)
        if known and size > 0:
            radius = (k if shape else number(row, 'pl_radj') * R_JUP / (size * R_SUN)) * draw(size, size * floor('st_raderr1', size, RADIUS_FLOOR)) * R_SUN
            if np.isfinite(radius).all():
                out['density'] = spread(mass * M_JUP / (4 / 3 * np.pi * radius ** 3) / 1000)
    return out


def summary(planet, r):
    '''The lines that end the run, from the result dict `r`.'''
    K, K_err = r['K']
    lines = [f'K = {value(K, K_err)} m/s' if K > 3 * K_err else f'K is not detected: under {r["K_limit"]:.3g} m/s (95%), {value(K, K_err)} m/s']
    e, w = r['e'], r['w']
    if r['orbit'] == 'eccentric':
        lines.append(f'e = {value(*e)}, w = {value(*w)} degrees (the star\'s; the planet\'s is 180 away)')
        lines.append(f"A circular transit fit gives {value(*r['a_circular_over_true'])} times the true a/R*")
    else:
        lines.append(f'e is under {r["e_limit"]:.2g} (95%); the eccentric fit has e = {value(*e)}, w = {value(*w)} degrees')
    lines.append(f"Orbit: {r['orbit']} ({r['why']})")
    if 'gravity' in r:
        lines.append(f"Gravity {value(*r['gravity'])} m/s2, log g {value(*r['log_g'])} (cgs), from K and the transit of {r['geometry']['reference']}; the star is not used")
    for name, words in ('mass', 'Mass'), ('mass_sin_i', 'Mass times sin i'):
        if name in r:
            m, error = r[name]
            earths = f' ({value(m * JUP_IN_EARTH, error * JUP_IN_EARTH)} Earth masses)' if m < 0.3 else ''
            lines.append(f'{words} {value(m, error)} Jupiter masses{earths}' + (f", density {value(*r['density'])} g/cm3" if 'density' in r else '') + ', with the archive\'s star')
    return lines


def figure(path, planet, fit, model, labels, P):
    '''The velocities folded on the orbit, with offsets, trend and other planets removed, and what is left over against time. `model` is the Orbit that was fitted and `fit` its results.'''
    from matplotlib import pyplot as plt
    q, linear = fit['best'], fit['linear']
    data, _ = model.parts(q, linear)
    e, w = (q[1], q[2]) if model.eccentric else (0., np.pi / 2)
    jitter = q[3 if model.eccentric else 1:][model.i]
    phase = (model.t - q[0] + P / 2) % P / P - 0.5
    grid = np.linspace(-0.5, 0.5, 600)
    fig, (top, low) = plt.subplots(2, 1, figsize=(6, 5.5), height_ratios=[2, 1])
    top.plot(grid, linear[0] * orbit.unit_velocity(q[0] + grid * P, P, q[0], e, w), color='0.25', lw=1.2, zorder=3)
    for n, label in enumerate(labels):
        at = model.i == n
        style = dict(fmt='o', ms=3, lw=0.7, alpha=0.8, color=f'C{n}')
        error = np.hypot(model.s, jitter)[at]
        top.errorbar(phase[at], data[at], error, label=label, **style)
        low.errorbar(model.t[at] - 2450000, (data - linear[0] * orbit.unit_velocity(model.t, P, q[0], e, w))[at], error, **style)
    top.set(xlabel='Orbital phase (transit at 0)', ylabel='Radial velocity (m/s)', title=planet, xlim=(-0.5, 0.5))
    top.legend(fontsize=7)
    low.axhline(0, color='0.25', lw=1.2)
    low.set(xlabel='BJD - 2450000', ylabel='Residual (m/s)')
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


@quiet
def velocities(planet, nlive=400, seed=1):
    '''
    Fit the public radial velocities of a planet, to find its mass, gravity and eccentricity.

        >>> from firefly import velocities
        >>> result = velocities('XO-3 b')

    The velocities are taken from the HARPS RVBank, HIRES (Butler et al. 2017) and the NASA
    Exoplanet Archive. Each instrument is given its own zero point and noise, and any velocities
    measured during a transit are removed. The period and transit time are taken from the archive.
    This is separate from firefly(), and has no effect on a transit fit. See ADR 0067.

    Parameters
    ----------
    planet : str
        The name of the planet, which is matched to the closest name in the NASA archive.
    nlive : int, optional
        The number of live points. The default is 400.
    seed : int, optional
        The seed of the sampler, so that the same velocities give the same result. The default is 1.

    Returns
    -------
    dict or None
        None if there are not enough velocities, or if the fit failed. Otherwise, a dictionary with
        the following entries, where each value is given along with its error:

        - K, in m/s, and its 95% upper limit, K_limit.
        - e and w, the eccentricity and the argument of periastron in degrees, and e_limit. The
          latter is the 95% upper limit on e, and w is that of the star.
        - orbit, which is 'eccentric', 'circular', 'not determined' or 'not judged', along with the
          reasons in why and conditions.
        - a_circular_over_true, the factor by which a/R* is wrong if the orbit is assumed to be
          circular.
        - gravity, in m/s2, and log_g, along with the transit parameters used in geometry.
        - mass or mass_sin_i, in Jupiter masses, and density, in g/cm3, where these can be found.
        - jitter, the additional noise of each instrument.
        - references, the papers which should be cited.

        The values of K, gravity and mass are those of the eccentric orbit if the planet is found to
        be eccentric, and of a circular orbit otherwise.

    The velocities, results and a plot are saved to firefly_runs/velocities/<planet>/.
    '''
    catalog = archive.catalog
    if catalog.nasa is None:
        catalog.load()
    highest, ratios = catalog.search(planet)
    say(match_line(planet, highest, ratios))
    planet = highest[0]
    row = catalog.nasa[catalog.nasa['pl_name'] == planet].iloc[0]
    ephemeris, _, note = candidates(planet, catalog)
    if ephemeris is None:
        say(f'The archive does not have a period and transit time for {planet}, which are required to fit the orbit. Nothing was fitted.')
        return None
    stage('Radial velocities')
    sets, _, failed = find_all(host_star(planet))
    if not sets:
        say(f'No public radial velocities of {host_name(planet)} were found' + (f" ({', '.join(failed)} could not be reached)." if failed else '.'))
        return None
    sets, left = choose(sets)
    for one, why in left:
        say(f'Not used: {one.describe()}: {why}.')
    P = ephemeris.P
    middle = float(np.median(np.concatenate([one.t for one in sets])))
    Tc = ephemeris.nearest(middle)[0]
    sets, notes = usable(split_upgrades(sets), P, Tc, duration(row, P))
    for line in notes:
        say(line)
    n = sum(len(one) for one in sets)
    if n < MIN_TO_FIT:
        say(f'Only {plural(n, "velocity", "velocities")} of {host_name(planet)} can be used, which is too few to fit an orbit.')
        return None
    for one in sets:
        say(f'Using {one.describe()}.')
    say(note)

    t, v, s = (np.concatenate([getattr(one, name) for one in sets]) for name in 'tvs')
    instrument = np.concatenate([np.full(len(one), k) for k, one in enumerate(sets)])
    stated = measured_error(ephemeris, middle) / 1440
    others, names, problems = other_planets(planet, catalog, t, s, number(row, 'st_mass'))
    if not np.isfinite(stated):
        stated = 0.05 * P
        problems.append('the archive states no error for the transit time')
    elif stated > 0.05 * P:
        problems.append(f'the transit time is uncertain by {stated * 24:.1f} h at the velocities')
    if names:
        say(f"Removed the other planets, assuming circular orbits with the periods in the archive: {', '.join(names)}.")
    span = np.ptp(t)
    job = dict(t=t, v=v, s=s, instrument=instrument, P=P, Tc=Tc, Tc_err=float(np.hypot(stated, CLOCK)), trend=0 if span < 5 * P else 1 if span < 365 else 2, others=np.array(others, float).reshape(-1, 3))
    try:
        with waiting(f'Fitting {n} velocities'):
            fit = fit_apart(job, nlive, seed)
    except FitFailed as e:
        say(f'Unable to fit the velocities: {e}.')
        return None

    parts = {kind: {k.split(' ', 1)[1]: x for k, x in fit.items() if k.startswith(kind)} for kind in ('eccentric', 'circular')}
    draws = parts['eccentric']['draws']
    K, e, w = draws[:, 0], draws[:, 2], draws[:, 3]
    n_nights = int(orbit.nights(t, np.zeros(len(t), int)).max() + 1)
    tide = tidal_amplitude(number(row, 'pl_bmassj'), number(row, 'st_mass'), number(row, 'st_rad'), P)
    grade, why, conditions = judge(K, e, w, float(parts['eccentric']['logz'] - parts['circular']['logz']), tide, n, n_nights, problems)
    eccentric = grade == 'eccentric'
    chosen = parts['eccentric' if eccentric else 'circular']
    K = chosen['draws'][:, 0]
    shape = geometry(planet)
    first = 4 if eccentric else 2
    result = dict(planet=planet, velocities=n, nights=n_nights, years=span / 365.25, orbit=grade, why=why, conditions=conditions, K=spread(K), K_limit=float(np.percentile(K, 95)), e=spread(e), e_limit=float(np.percentile(e, 95)),
                  w=direction(w), a_circular_over_true=spread(orbit.stretch(e, w)), **derived(K, e if eccentric else np.zeros(len(K)), P, shape, row, seed), geometry=shape,
                  jitter={one.instrument: spread(chosen['draws'][:, first + k]) for k, one in enumerate(sets)}, others=names, ephemeris=dict(source=ephemeris.source, P=P, Tc=Tc, Tc_err=job['Tc_err']),
                  references=sorted({f'{one.reference} ({one.source})' for one in sets}), sources_that_failed=failed)
    for line in summary(planet, result):
        say(line)

    folder = os.path.join('firefly_runs', 'velocities', planet)
    os.makedirs(folder, exist_ok=True)
    pd.DataFrame(dict(BJD=t, velocity=v, error=s, instrument=[sets[k].instrument for k in instrument], reference=[sets[k].reference for k in instrument])).to_csv(os.path.join(folder, 'velocities.csv'), index=False)
    with open(os.path.join(folder, 'result.json'), 'w', encoding='utf-8') as f:
        json.dump(finite(result), f, indent=2, allow_nan=False)
    try:
        model = orbit.Orbit(**{**job, 'others': others}, eccentric=eccentric)
        figure(os.path.join(folder, f'{planet} velocities.png'), planet, chosen, model, [one.instrument for one in sets], P)
    except Exception as e_:
        say(f'Unable to create the plot of the velocities ({type(e_).__name__}: {e_}).')
    say(f'The velocities, the result and a plot are in {folder}. Please cite: ' + '; '.join(result['references']) + '.')
    return result
