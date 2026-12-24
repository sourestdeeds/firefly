"""
Sudden jumps in the residuals of a fit (ADR 0077): a mirror segment of JWST that moves shifts the flux by some hundred ppm within seconds, which no polynomial can follow.
"""
import glob
import os
import re

import numpy as np
from pandas import DataFrame, read_csv

SIDE = 10.              # minutes on either side whose means are compared
LEAST = 8               # points there, at least
SIGMA = 4.5             # errors that make a difference a jump: 0.6% of curves of white noise have one, and 92% of steps of 7 errors are found
EDGE = 0.25             # a jump across which the model itself changes by this share of the depth is at the start or end of the transit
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
        left[k] = False                 # also where two exposures are further apart than that
    return sorted(found, key=lambda j: j['time'])


def at_edge(time, model, when, side=SIDE):
    '''Whether the transit `model` changes by more than EDGE of its depth between `side` minutes before and after `when`.'''
    before, after = np.interp([when - side / 1440, when + side / 1440], time, model)
    return abs(after - before) > EDGE * (np.max(model) - np.min(model))


def in_fit(exo_folder, filters, P):
    '''
    The jumps in the fitted light curves of the filters with the indices `filters`, below `exo_folder`, as a DataFrame with the columns filter, epoch, time (BJD), hours (from the middle of the transit),
    size, error (of the normalised flux), sigma and edge. `edge` says that it is at the start or end of the transit, where a wrong time or shape of the model looks like a jump. `P` is the period in
    days.
    '''
    rows = []
    for i in filters:
        for path in glob.glob(os.path.join(glob.escape(exo_folder), 'fitted_lightcurves', f't0_f{i}_e*_detrended.csv')):
            curve = read_csv(path).sort_values('Time')
            phase = (curve['Phase'].to_numpy(float) + 0.5) % 1 - 0.5
            model = curve['Best fit curve'].to_numpy(float)
            for j in find(curve['Time'], curve['Normalised flux'] - curve['Best fit curve']):
                rows.append(dict(filter=i, epoch=int(re.search(r'_e(\d+)_', os.path.basename(path)).group(1)), time=j['time'], hours=float(np.interp(j['time'], curve['Time'], phase)) * P * 24,
                                 size=j['size'], error=j['error'], sigma=j['sigma'], edge=bool(at_edge(curve['Time'], model, j['time']))))
    return DataFrame(rows, columns=['filter', 'epoch', 'time', 'hours', 'size', 'error', 'sigma', 'edge']).sort_values(['filter', 'time'], ignore_index=True)
