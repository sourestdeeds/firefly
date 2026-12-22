"""
An ephemeris from the light curves themselves (ADR 0015).

A mid-time for each curve from a fixed transit shape slid along the data, then a weighted
linear fit of the times against the epoch, as the SPEARNET papers do for their Eq. 3. The
mid-time of a symmetric transit is insensitive to the depth, a/R* and limb darkening of the
shape, so the archive's values are enough to find it.
"""
import math
from dataclasses import dataclass, field

import batman
import numpy as np

from ..utils.binning import red_noise_beta
from ..utils.constants import AU, R_SUN
from ..utils.geometry import impact_parameter

MIN_POINTS = 30         # a curve with fewer points is not timed
MIN_SIDE = 5            # points needed before ingress and after egress
MIN_IN_TRANSIT = 10
SCAN_STEPS = 50         # steps across one transit duration, either side of the guess
GENERIC_LD = (0.35, 0.25)
BIN_MINUTES = 10
CLIP_SIGMA = 4.
MIN_DETECTION = 25.     # chi-squared the transit must remove from a flat baseline (5 sigma)
MIN_EPOCHS = 3          # distinct epochs a linear fit needs


@dataclass
class TimeFit:
    '''One curve's mid-time: `time` and its `error` in days, the reduced chi-squared and beta.'''
    time: float
    error: float
    chi2r: float
    beta: float


@dataclass
class LinearFit:
    '''
    T0 + P * (epoch - ref_epoch) fitted to mid-times: P, T0 (at epoch `ref_epoch`) and their
    errors in days, the reduced chi-squared, the error scale applied, the residuals
    (observed minus calculated, days) and which curves were kept.
    '''
    P: float
    P_error: float
    T0: float
    T0_error: float
    ref_epoch: int
    chi2r: float
    scale: float
    residuals: np.ndarray
    kept: np.ndarray


@dataclass
class DataEphemeris:
    '''
    The result for a set of curves. `ok` says whether the data's ephemeris may be used and
    `reason` why not; `fit` is the linear fit, `rows` one dict per curve (label, epoch, time,
    error, kept, note).
    '''
    ok: bool
    reason: str = ''
    fit: LinearFit = None
    rows: list = field(default_factory=list)


def transit_shape(P, rp, a, inc, u=GENERIC_LD):
    '''The batman parameters of a circular transit of period `P` (days), Rp/R*, a/R*,
    inclination (degrees) and quadratic limb darkening `u`.'''
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0., P, rp, a, inc, 0., 90.
    p.u, p.limb_dark = list(u), 'quadratic'
    return p


def shape_from_priors(priors, host_r):
    '''
    The (Rp/R*, a/R*, inclination) of the transit shape to slide along the data, from the
    priors table of a run and the host radius `host_r` (solar radii): Rp/R* is the middle of the
    uniform prior on it (the archive value is at the middle), a/R* is the `a` prior (in AU) over
    the radius, and the inclination is its prior's centre. For an eccentric orbit a/R* and the inclination are
    those of the circular orbit with the same transit (Dawson and Johnson 2012, arXiv:1203.5537): the planet
    crosses the star g = (1 + e sin w) / sqrt(1 - e^2) times as fast, at the same b (ADR 0066). Returns a tuple.
    '''
    def row(name):
        return priors[priors['Parameter'] == name].iloc[0]
    rp = row('rp')
    a, inc = float(row('a')['Input_A']) * AU / (host_r * R_SUN), float(row('inc')['Input_A'])
    names = set(priors['Parameter'])
    e, w = (float(row(p)['Input_A']) if p in names else 0. for p in ('ecc', 'w'))
    if 0 < e < 1:
        g = (1 + e * math.sin(math.radians(w))) / math.sqrt(1 - e ** 2)
        b = impact_parameter(a, inc, e, w)
        a *= g
        inc = math.degrees(math.acos(min(max(b / a, -1.), 1.)))
    return float((float(rp['Input_A']) + float(rp['Input_B'])) / 2), a, inc


def covers_the_transit(time, centre, t14):
    '''
    Returns (True, '') if the curve has points in the transit (at least MIN_IN_TRANSIT) and
    before ingress and after egress (at least MIN_SIDE each), around `centre` for a transit of
    `t14` minutes, else (False, why). Time and centre in days.
    '''
    half = t14 / 2 / 1440.
    before = int((time < centre - half).sum())
    after = int((time > centre + half).sum())
    inside = len(time) - before - after
    if len(time) < MIN_POINTS:
        return False, f'only {len(time)} points'
    if inside < MIN_IN_TRANSIT:
        return False, f'only {inside} points in the transit'
    if before < MIN_SIDE or after < MIN_SIDE:
        return False, 'does not reach both sides of the transit'
    return True, ''


def fit_midtime(time, flux, error, centre, t14, P, rp, a, inc):
    '''
    The mid-time of one transit.

    A fixed transit shape (`P`, `rp`, `a`, `inc` and generic limb darkening) multiplied by a
    straight baseline is slid along the curve: a coarse scan of the mid-time over one transit
    duration either side of `centre` (SCAN_STEPS steps), then a quadratic through the
    chi-squared around the best step for the time and its error. The error is scaled up by
    the larger of 1, the square root of the reduced chi-squared and beta (red noise, binned
    to BIN_MINUTES). Times and `centre` in days, `t14` in minutes.

    Returns a TimeFit, or a str saying why the curve cannot be timed: it does not cover the
    transit, the shape removes less than MIN_DETECTION from the chi-squared of a flat baseline
    (no transit is there), or the best time is at the edge of the scan (it is outside it).
    '''
    time, flux, error = (np.asarray(v, float) for v in (time, flux, error))
    good = np.isfinite(time) & np.isfinite(flux) & np.isfinite(error) & (error > 0)
    time, flux, error = time[good], flux[good], error[good]
    ok, why = covers_the_transit(time, centre, t14)
    if not ok:
        return why
    scale = np.median(flux)
    flux, error = flux / scale, error / scale
    width = t14 / 1440.
    steps = np.linspace(-width, width, 2 * SCAN_STEPS + 1)
    shape = transit_shape(P, rp, a, inc)

    def fit_at(dt):
        """chi-squared and fitted flux with the shape's mid-time at centre + dt."""
        shape.t0 = centre + dt
        model = batman.TransitModel(shape, time).light_curve(shape)
        design = np.vstack([model, model * (time - shape.t0)]).T / error[:, None]
        coef, *_ = np.linalg.lstsq(design, flux / error, rcond=None)
        fitted = design @ coef * error
        return float(np.sum(((fitted - flux) / error) ** 2)), fitted

    flat = np.vstack([np.ones(len(time)), time - centre]).T / error[:, None]
    chi2_flat = float(np.sum((flat @ np.linalg.lstsq(flat, flux / error, rcond=None)[0]
                              - flux / error) ** 2))
    values = np.array([fit_at(dt)[0] for dt in steps])
    best = int(values.argmin())
    if chi2_flat - values[best] < MIN_DETECTION:
        return 'no transit is detected (it removes too little chi-squared from a flat baseline)'
    if best in (0, len(steps) - 1):
        return 'the transit is not inside the scan around the expected time'
    near = slice(max(best - 3, 0), min(best + 4, len(steps)))
    c2, c1, c0 = np.polyfit(steps[near] - steps[best], values[near], 2)
    if c2 <= 0:
        return 'the chi-squared has no minimum'
    offset = -c1 / (2 * c2)
    chi_min = c0 - c1 ** 2 / (4 * c2)
    dof = len(time) - 3
    fitted = steps[best] + offset
    resid = flux - fit_at(fitted)[1]
    beta = red_noise_beta(time, resid, error, BIN_MINUTES / 1440.)
    beta = 1. if not np.isfinite(beta) else beta
    chi2r = chi_min / dof
    factor = max(1., np.sqrt(chi2r), beta)
    return TimeFit(time=centre + fitted, error=factor / np.sqrt(c2), chi2r=chi2r, beta=beta)


def _worst_curve(epochs, times, errors, keep):
    """
    The index of the kept curve that is furthest from a robust line through the kept curves,
    or None if no curve is more than CLIP_SIGMA away.

    The line is the Theil-Sen one (the median of the slopes between every pair of epochs),
    which one bad curve cannot pull towards itself as it can a weighted fit. A curve's distance
    is its residual over the larger of its own error and the robust scatter of the residuals
    (1.4826 x the median absolute residual), so curves that all scatter more than their errors
    say are not clipped to pieces. A curve whose removal would leave fewer than MIN_EPOCHS
    distinct epochs is not considered.
    """
    indices = np.where(keep)[0]
    x, y = epochs[indices], times[indices]
    slopes = [(y[j] - y[i]) / (x[j] - x[i]) for i in range(len(x)) for j in range(i + 1, len(x))
              if x[j] != x[i]]
    slope = np.median(slopes)
    resid = y - (np.median(y - slope * x) + slope * x)
    scatter = 1.4826 * np.median(np.abs(resid))
    z = np.abs(resid) / np.maximum(errors[indices], scatter)
    for k in np.argsort(-z):
        if z[k] <= CLIP_SIGMA:
            return None
        mask = keep.copy()
        mask[indices[k]] = False
        if len(set(epochs[mask])) >= MIN_EPOCHS:
            return int(indices[k])
    return None


def linear_ephemeris(epochs, times, errors, t14):
    '''
    Fit times = T0 + P (epoch - ref_epoch) by weighted least squares.

    `epochs` are integers, `times` and `errors` in days, `t14` in minutes. The reference epoch
    is the rounded weighted mean epoch, so that T0 and P are uncorrelated. Curves far from the
    line are dropped one at a time (see `_worst_curve`) while at least MIN_EPOCHS distinct
    epochs remain and no more than a third are gone. The errors are scaled by the square root
    of the reduced chi-squared when it exceeds 1.

    Returns (LinearFit, '') or (None, why): fewer than MIN_EPOCHS distinct epochs, or a
    residual of t14 / 2 or more (the epochs were probably rounded wrongly).
    '''
    epochs, times, errors = (np.asarray(v, float) for v in (epochs, times, errors))
    ref = int(round(np.average(epochs, weights=1 / errors ** 2)))

    def solve(mask):
        x, y, w = epochs[mask] - ref, times[mask], 1 / errors[mask] ** 2
        design = np.vstack([np.ones(mask.sum()), x]).T
        cov = np.linalg.inv(design.T @ (design * w[:, None]))
        beta = cov @ (design.T @ (w * y))
        return beta, cov, y - design @ beta, w

    keep = np.ones(len(times), bool)
    for _ in range(max(len(times) // 3, 1)):
        worst = _worst_curve(epochs, times, errors, keep)
        if worst is None:
            break
        keep[worst] = False
    if len(set(epochs[keep])) < MIN_EPOCHS:
        return None, f'fewer than {MIN_EPOCHS} distinct epochs'
    beta, cov, resid, w = solve(keep)
    full = times - (beta[0] + beta[1] * (epochs - ref))
    dof = keep.sum() - 2
    chi2r = float(np.sum(resid ** 2 * w) / dof) if dof > 0 else 1.
    scale = max(1., np.sqrt(chi2r))
    if np.abs(full[keep]).max() >= t14 / 2 / 1440.:
        return None, 'a residual is larger than half the transit duration'
    return LinearFit(P=float(beta[1]), P_error=float(np.sqrt(cov[1, 1]) * scale),
                     T0=float(beta[0]), T0_error=float(np.sqrt(cov[0, 0]) * scale),
                     ref_epoch=ref, chi2r=chi2r, scale=float(scale),
                     residuals=full, kept=keep), ''


def data_ephemeris(curves, t0, P, t14, rp, a, inc):
    '''
    The ephemeris of a set of curves, from a mid-time each and a linear fit.

    `curves` is a list of (label, time, flux, error, usable): arrays in days (flux and error
    in the same units), and False in `usable` for a curve that must not be timed (a WFC3
    visit, whose ramps bias a time). `t0`, `P` (days) and `t14` (minutes) are the archive's:
    they place each curve at an integer epoch and a transit within it. `rp`, `a` and `inc` are
    the shape of the transit that is slid along the data.

    Returns a DataEphemeris. `ok` is False, with the reason, if fewer than MIN_EPOCHS distinct
    epochs could be timed or the linear fit failed (see linear_ephemeris).
    '''
    rows, epochs, times, errors = [], [], [], []
    for label, time, flux, error, usable in curves:
        row = dict(label=label, epoch=None, time=None, error=None, kept=False, note='')
        rows.append(row)
        if not usable:
            row['note'] = 'not timed (systematics model)'
            continue
        time = np.asarray(time, float)
        epoch = int(round((np.median(time) - t0) / P))
        fit = fit_midtime(time, flux, error, t0 + epoch * P, t14, P, rp, a, inc)
        if isinstance(fit, str):
            row['note'] = fit
            continue
        row.update(epoch=epoch, time=fit.time, error=fit.error)
        epochs.append(epoch)
        times.append(fit.time)
        errors.append(fit.error)
    if len(set(epochs)) < MIN_EPOCHS:
        return DataEphemeris(False, f'{len(set(epochs))} distinct epochs could be timed, '
                             f'at least {MIN_EPOCHS} are needed', rows=rows)
    fit, why = linear_ephemeris(epochs, times, errors, t14)
    if fit is None:
        return DataEphemeris(False, why, rows=rows)
    timed = [r for r in rows if r['time'] is not None]
    for r, kept in zip(timed, fit.kept):
        r['kept'] = bool(kept)
        if not kept:
            r['note'] = 'dropped: far from the line'
    return DataEphemeris(True, fit=fit, rows=rows)
