"""
Sudden jumps in the residuals of a fit (ADR 0077): a mirror segment of JWST that moves shifts the flux by some hundred ppm within seconds, which no polynomial can follow.
"""
import numpy as np

SIDE = 10.              # minutes on either side whose means are compared
LEAST = 8               # points there, at least
SIGMA = 5.              # errors that make a difference a jump
GAP = 3.                # a pause of this many exposures inside the window, and nothing is said of that time


def differences(time, residual, side=SIDE):
    '''
    For every point with a full window: the mean residual of the `side` minutes from it on less that of the `side` minutes before it. `time` in days, sorted. Returns (indices of the points, the
    differences, their error), empty arrays and NaN if the curve is too short. The error is the larger of what the noise of neighbouring points gives and of what the differences scatter by themselves.
    '''
    time, residual = np.asarray(time, float), np.asarray(residual, float)
    nothing = np.array([], int), np.array([]), np.nan
    if len(time) < 2 * LEAST:
        return nothing
    step = np.median(np.diff(time))
    n = max(LEAST, int(round(side / 1440 / step)))
    if len(time) < 3 * n:
        return nothing
    total = np.concatenate([[0.], np.cumsum(residual)])
    at = np.arange(n, len(time) - n + 1)
    size = (total[at + n] - 2 * total[at] + total[at - n]) / n
    last = np.concatenate([[0], np.cumsum(np.diff(time) > GAP * step)])           # pauses up to each point
    whole = last[at + n - 1] == last[at - n]
    at, size = at[whole], size[whole]
    if not len(at):
        return nothing
    white = np.std(np.diff(residual)) / 2 ** 0.5 * (2 / n) ** 0.5
    return at, size, max(white, 1.4826 * np.median(np.abs(size - np.median(size))))


def find(time, residual, side=SIDE, sigma=SIGMA):
    '''The jumps in the residuals of one light curve, a list of dicts with the `time` (days, between two exposures), the `size`, its `error` and their ratio `sigma`, in order of time.'''
    time = np.asarray(time, float)
    at, size, error = differences(time, residual, side)
    strength, found = np.abs(size) / error if len(at) else size, []
    left = strength >= sigma if len(at) else np.array([], bool)
    while left.any():
        k = int(np.argmax(np.where(left, strength, 0)))
        when = (time[at[k]] + time[at[k] - 1]) / 2
        found.append(dict(time=float(when), size=float(size[k]), error=float(error), sigma=float(strength[k])))
        left &= np.abs(time[at] - when) > side / 1440
    return sorted(found, key=lambda j: j['time'])
