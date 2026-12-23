"""
Whether a planet's period is changing, from its mid-transit times (ADR 0053, after Adams et al. 2024, arXiv:2404.07339, Section 5.4): a constant period
against one that changes steadily, compared by the BIC, with the errors scaled up to fit and with every time left out in turn.
"""
import math
from dataclasses import dataclass, field

import numpy as np

CHANGING, POSSIBLE, CONSTANT = 'changing', 'possible', 'constant'
SURE, WORTH_A_LOOK = 30., 10.        # Delta BIC; the first is Adams et al.'s cut, "somewhat arbitrary" in their words
INFLUENCE = 0.25                     # a time that alone changes Delta BIC by more than this share is named
MIN_TIMES, MIN_EPOCHS = 5, 3


@dataclass
class PeriodChange:
    '''
    The result of period_change.

    Attributes
    ----------
    grade : str
        Either 'changing', 'possible' or 'constant'.
    rate, rate_error : float
        The change in the period and its error, in milliseconds per year.
    delta_bic : float
        How strongly a changing period is preferred over a constant one, using the Bayesian
        information criterion (BIC).
    rescaled : float
        The same, once the errors have been increased by a factor of scale to match the scatter.
    robust : float
        The smallest value of rescaled when any one of the times is removed.
    influential : list of int
        The positions of the times which have the greatest effect on the result.
    P, T0, ref_epoch : float
        The constant period and T0 in days, and the epoch at which T0 is given.
    residuals : array
        The difference between each time and the constant period, in days.
    '''
    grade: str
    rate: float
    rate_error: float
    delta_bic: float
    rescaled: float
    robust: float
    scale: float
    P: float
    T0: float
    ref_epoch: int
    residuals: np.ndarray
    influential: list = field(default_factory=list)

    def sentence(self):
        '''The result in words.'''
        rate = f'{self.rate:+.1f} +- {self.rate_error:.1f} ms per year'
        if self.grade == CONSTANT:
            return f'The period is constant within the errors ({rate}).'
        return (f"The period {'is changing' if self.grade == CHANGING else 'may be changing'}: {rate} (Delta BIC {self.delta_bic:.0f}; {self.rescaled:.0f} with the errors "
                f'increased by a factor of {self.scale:.2f}, and {self.robust:.0f} without the most important time).')


def _fit(x, y, error, order):
    '''Weighted polynomial of the given order: (coefficients from the constant up, their covariance, chi-squared).'''
    span = max(np.abs(x).max(), 1.)
    design = np.vander(x / span, order + 1, increasing=True) / error[:, None]
    covariance = np.linalg.inv(design.T @ design)
    best = covariance @ (design.T @ (y / error))
    to_epochs = span ** -np.arange(order + 1.)
    return best * to_epochs, covariance * np.outer(to_epochs, to_epochs), float(np.sum((y / error - design @ best) ** 2))


def _delta_bic(x, y, error):
    '''BIC of the constant period less that of the changing one.'''
    return _fit(x, y, error, 1)[2] - _fit(x, y, error, 2)[2] - math.log(len(x))


def period_change(epochs, times, errors):
    '''
    Test whether the period of a planet is changing, using the times of its transits.

    A changing period does not prove that the orbit is shrinking. Over a few years, the slow
    rotation of an eccentric orbit has the same appearance.

    Parameters
    ----------
    epochs : sequence of int
        The number of each transit, counted in orbits.
    times, errors : sequence of float
        The time of each transit and its error in days, all in the same time system, such as BJD
        in TDB. Only the times of single transits should be used. A published T0, or a time
        measured from several transits combined, has a much smaller error and would dominate the
        result.

    Returns
    -------
    PeriodChange
        The result, which can be described in words with result.sentence().

    Raises
    ------
    ValueError
        If there are fewer than 5 times or 3 different epochs, or if any of the values are not
        valid.
    '''
    epochs, times, errors = (np.asarray(v, float) for v in (epochs, times, errors))
    if not (len(epochs) == len(times) == len(errors)):
        raise ValueError('epochs, times and errors must be as long as each other.')
    if len(times) < MIN_TIMES or len(set(epochs)) < MIN_EPOCHS:
        raise ValueError(f'{MIN_TIMES} times at {MIN_EPOCHS} different epochs are needed to tell a changing period from a constant one.')
    if not (np.isfinite(epochs).all() and np.isfinite(times).all() and (np.isfinite(errors) & (errors > 0)).all()):
        raise ValueError('Every epoch and time must be a number and every error a positive one.')
    ref = int(round(np.average(epochs, weights=errors ** -2)))
    x, start = epochs - ref, float(np.median(times))
    y = times - start                                       # days since the middle: a BJD to a tenth of a second leaves few digits
    (t0, P), _, chi2 = _fit(x, y, errors, 1)
    scale = max(1., math.sqrt(chi2 / (len(x) - 2)))
    scaled = errors * scale
    curve, covariance, _ = _fit(x, y, scaled, 2)
    per_year = 2 * 365.25 / P * 86400 * 1000                # dP/dE is twice the quadratic term; days per epoch to ms per year
    nominal, rescaled = _delta_bic(x, y, errors), _delta_bic(x, y, scaled)
    without = np.full(len(x), np.nan)
    for i in range(len(x)):
        keep = np.arange(len(x)) != i
        if len(set(epochs[keep])) >= MIN_EPOCHS:
            chi = _fit(x[keep], y[keep], errors[keep], 1)[2]
            own = max(1., math.sqrt(chi / max(keep.sum() - 2, 1)))        # the scale belongs to the times that are left
            without[i] = _delta_bic(x[keep], y[keep], errors[keep] * own)
    robust = float(min(rescaled, np.nanmin(without)))
    moved = np.abs(without - rescaled)
    influential = [int(i) for i in np.argsort(-np.nan_to_num(moved)) if moved[i] > INFLUENCE * abs(rescaled) and max(rescaled, without[i]) > WORTH_A_LOOK][:5]
    return PeriodChange(grade=CHANGING if robust > SURE else POSSIBLE if robust > WORTH_A_LOOK else CONSTANT, rate=float(curve[2] * per_year),
                        rate_error=float(math.sqrt(covariance[2, 2]) * per_year), delta_bic=float(nominal), rescaled=float(rescaled), robust=robust, scale=float(scale), P=float(P),
                        T0=float(t0 + start), ref_epoch=ref, residuals=y - t0 - P * x, influential=influential)
