"""
Whose ephemeris to start from: ExoClock by default, NASA when the data say so (ADR 0025).

The forward test of ADR 0025 (318 planets, 3,944 TESS transits from 2024 on, both archives' ephemerides older than the
data) found ExoClock closer than NASA on 85% of planets and on 96% of those where they disagree. The owner chose to
keep a guard in case either archive goes stale: NASA replaces ExoClock only when the two disagree by more than
3 sigma (their stated errors inflated by what the test measured) and the timings the planet's own curves give favour
NASA by more than 3 standard errors.
"""
import time
from dataclasses import dataclass

import numpy as np

# Residual over stated error, root-mean-square, in the forward test of 2026-12-12 (ADR 0025)
EXOCLOCK_INFLATION = 2.05      # applied to ExoClock's errors where an uncertainty is used (the period prior)
NASA_MEASURED_INFLATION = 5.17  # used only in the test of whether the two disagree
NASA_INFLATION = 1.0           # NASA's errors are used as stated, as before: inflating them is a separate change
SIGMAS = 3.0                   # the two disagree beyond this many (inflated) sigma
MARGIN = 3.0                   # NASA must be better than ExoClock by this many standard errors of the data's offset
MIN_TIMED = 2                  # curves that must be timed for the data to say anything
STALE_MINUTES = 10.0            # ExoClock's (inflated) error at today's date beyond which NASA's ephemeris is used if it is much better (ADR 0058)
STALE_RATIO = 0.5              # and what much better means: NASA's (inflated) error is under this share of ExoClock's
MAX_GAP_DAYS = 3.0             # beyond this the two predict different transits and cannot be compared
# Whether the period the curves measure replaces the archive's at the centre of the prior: 'compare' is the rule of
# ADR 0015 (only if its error is smaller than the archive's width, which is ExoClock's error x 2.05 here); 'always'
# lets it win whenever at least MIN_EPOCHS epochs could be timed (ADR 0025, to be decided by the owner)
DATA_PERIOD_RULE = 'compare'
CITATION = 'Kokori et al. 2025, arXiv:2511.14407'


@dataclass
class Ephemeris:
    """A linear ephemeris: mid-time `t0` and period `P` (BJD_TDB, days) with their errors, and where it came from."""
    source: str
    t0: float
    t0_err: float
    P: float
    P_err: float
    ref: str = ''

    @property
    def inflation(self):
        return EXOCLOCK_INFLATION if self.source == 'ExoClock' else NASA_INFLATION

    def at(self, epoch):
        """(predicted mid-time, its stated error) at `epoch` orbits from this ephemeris's own t0."""
        return self.t0 + epoch * self.P, float(np.hypot(self.t0_err, epoch * self.P_err))

    def nearest(self, time):
        """(predicted mid-time, its stated error) of the transit nearest `time` (BJD): each archive counts epochs from its own t0."""
        return self.at(round((time - self.t0) / self.P))

    def period_width(self):
        """The width of the period prior: the stated error, inflated by what was measured for this source."""
        return self.inflation * self.P_err


def _nasa(row):
    """NASA's ephemeris from a row of the NASA table, or None if it has no period or mid-time."""
    try:
        t0, P = float(row['pl_tranmid']), float(row['pl_orbper'])
    except (KeyError, TypeError, ValueError):
        return None
    if not (t0 > 0 and P > 0):
        return None
    def err(k):
        try:
            value = float(row[k])
        except (KeyError, TypeError, ValueError):       # absent, None, pd.NA or text: no error stated
            return np.nan
        return abs(value) if np.isfinite(value) else np.nan
    return Ephemeris('NASA', t0, err('pl_tranmiderr1'), P, err('pl_orbpererr1'))


def _exoclock(row):
    return Ephemeris('ExoClock', row['t0'], row['t0_err'], row['P'], row['P_err'], str(row.get('ref', '')))


def measured_error(ephemeris, time):
    """The error in minutes of the predicted transit nearest `time` (BJD), the stated one inflated by what the forward test of ADR 0025 measured for its source."""
    factor = EXOCLOCK_INFLATION if ephemeris.source == 'ExoClock' else NASA_MEASURED_INFLATION
    return factor * ephemeris.nearest(time)[1] * 1440


def stale(exo, nasa, time):
    """Whether ExoClock's ephemeris no longer says when the transit is at `time` and NASA's does (ADR 0058)."""
    ours, theirs = measured_error(exo, time), measured_error(nasa, time)
    return bool(ours > STALE_MINUTES and theirs < STALE_RATIO * ours)


def today():
    """Now, as a Julian date."""
    return time.time() / 86400 + 2440587.5


def candidates(planet, catalog, mode='auto'):
    """
    The ephemeris to start from and the one to fall back on, as (default, other, note).

    `catalog` is the ArchiveCatalog, `mode` 'auto' (ExoClock if it has the planet, NASA otherwise, NASA the other),
    'exoclock' (ExoClock if it has the planet, no other; 'auto' takes NASA's alone when ExoClock's is `stale`) or 'nasa' (NASA alone, as before ADR 0025). `default` is None
    if NASA has no ephemeris for the planet either; `other` is None unless both archives have one. `note` is one line
    saying where the ephemeris comes from, for the log.
    """
    row = None
    if getattr(catalog, 'nasa', None) is not None:
        hit = catalog.nasa[catalog.nasa['pl_name'] == planet]
        row = hit.iloc[0] if len(hit) else None
    nasa = _nasa(row) if row is not None else None
    exo_row = catalog.exoclock_row(planet) if hasattr(catalog, 'exoclock_row') and mode != 'nasa' else None
    exo = _exoclock(exo_row) if exo_row else None
    if exo is None:
        table = getattr(catalog, 'exoclock', None)
        if mode == 'nasa':
            why = ''
        elif table is None or not len(table):
            why = ' (the ExoClock table is unavailable: it could not be downloaded and none is cached)'
        else:
            why = ' (ExoClock has no entry for it)'
        return nasa, None, f'Ephemeris from the NASA archive{why}.'
    # NASA can only be the fallback if it states errors: without them the test of whether the two disagree, and the
    # width of a period prior taken from NASA, are undefined (ADR 0025, decision 3)
    if nasa is not None and not all(np.isfinite(x) and x > 0 for x in (nasa.t0_err, nasa.P_err)):
        nasa = None
    now = today()
    if mode == 'auto' and nasa is not None and stale(exo, nasa, now):
        return nasa, None, (f"Ephemeris from NASA: ExoClock's is uncertain by {measured_error(exo, now):.0f} min today, NASA's by {measured_error(nasa, now):.0f} min "
                            f"(errors inflated as measured in ADR 0025; ADR 0058).")
    note = (f'Ephemeris from ExoClock ({CITATION}): P = {exo.P:.8f} +- {exo.P_err:.1e} d, '
            f'T0 = {exo.t0:.5f} +- {exo.t0_err:.1e}.')
    return exo, (nasa if mode == 'auto' else None), note


def disagree(default, other, time):
    """
    Whether the two predict the transit nearest `time` (BJD, the middle of the data) more than SIGMAS apart, their errors inflated by what the forward
    test measured. Returns (True or False, the gap in minutes, the number of sigma).
    """
    measured = lambda e: EXOCLOCK_INFLATION if e.source == 'ExoClock' else NASA_MEASURED_INFLATION
    td, sd = default.nearest(time)
    to, so = other.nearest(time)
    if not (np.isfinite(sd) and np.isfinite(so)):
        return False, abs(td - to) * 1440, np.nan       # an error is missing: the two cannot be compared
    inflated = float(np.hypot(measured(default) * sd, measured(other) * so))
    gap = abs(td - to)
    if gap > MAX_GAP_DAYS:
        return False, gap * 1440, np.inf           # different transits: they cannot be compared
    return bool(inflated > 0 and gap > SIGMAS * inflated), gap * 1440, (gap / inflated if inflated > 0 else np.inf)


def choose(default, other, timings):
    """
    The guard (ADR 0025). `timings` is a list of (mid-time, error) of the planet's own curves, each timed with a
    scan wide enough to find the transit near either prediction. `other` replaces `default` only if the offset of the
    timings from `other`'s predictions is smaller than from `default`'s by more than MARGIN standard errors of the mean.
    Returns (the chosen ephemeris, a dict of what was found).
    """
    info = dict(timed=len(timings))
    if other is None or len(timings) < MIN_TIMED:
        info['branch'] = 'no other ephemeris' if other is None else f'only {len(timings)} curves timed'
        return default, info
    times, errs = (np.array(x, float) for x in zip(*timings))
    w = 1 / errs ** 2
    offset = lambda e: float(np.average((times - np.array([e.nearest(t)[0] for t in times])) * 1440, weights=w))
    se = float(1 / np.sqrt(w.sum()) * 1440)
    od, oo = offset(default), offset(other)
    info.update(offset_default_min=od, offset_other_min=oo, se_min=se)
    if abs(oo) + MARGIN * se < abs(od):
        info['branch'] = 'the data favour the other archive'
        return other, info
    info['branch'] = 'the data do not favour the other archive by the margin'
    return default, info
