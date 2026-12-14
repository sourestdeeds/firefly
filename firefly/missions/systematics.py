"""
What the systematics models of different missions share (ADR 0032).

TransitFit calls a custom detrending model as f(lightcurve, q0, ..., qn, t0, P) and gives it the curve's times and flux
and nothing else. A systematics model that needs more about each exposure than that (the scan direction and orbit
of a WFC3 exposure; the roll angle, background and contamination of a CHEOPS exposure; the arclength of a K2 exposure)
cannot take it from the curve, so the mission records it against the exposure's time while it reads the data and the
model looks it up again at fit time. This module is that record: a table of columns keyed by time, a lookup that
refuses a time it does not hold (a wrong guess would be silent), and a class that pickles with its table for
`nprocs > 1`.

A subclass names its columns, fills the table from `record`, and writes `__call__` with its own coefficients spelled
out, because TransitFit counts the coefficients from the signature (`inspect.signature`) and so a `*q` cannot be used.
The model itself (Eq. 29 for WFC3; for CHEOPS, linear terms in the regressors) and the mapping from the fitted
coefficients in [-1, 1] to physical ones belong to the subclass.
"""
import numpy as np

# Times that differ by less than this (days, about 9 ms) are the same exposure
TIME_TOLERANCE = 1e-7


class TableSystematics:
    '''
    A TransitFit custom detrending model that looks per-exposure facts up by time. Subclass it:

        class RollAngleSystematics(TableSystematics):
            columns = ('roll_angle', 'background')
            def add(self, time, roll_angle, background):
                self.record(time, roll_angle=roll_angle, background=background)
            def __call__(self, lightcurve, q0, q1, q2, t0, P):
                roll_angle, background = self.lookup(lightcurve.times)
                ...

    TransitFit calls `__call__` with the curve and the fitted coefficients, then compares the flux it returns with the
    transit model. The table is filled by the mission before the fit starts, from the whole data of every curve this
    model is used for, including any exposures the mission then drops.
    '''

    columns = ()        # the names of the looked-up columns, in table order (time is the first column of the table)

    def __init__(self):
        '''An empty table.'''
        self._table = np.empty((0, 1 + len(self.columns)))      # time, then `columns`

    def record(self, time, **columns):
        '''
        Add exposures to the table. `time` is an array in days and `columns` has one equal-length array for each of the
        class's `columns`. A repeated visit is not an error: its rows are kept in time order.

        Raises
        ------
        ValueError
            If the columns given are not exactly the class's, a length differs, or `time` is not increasing.
        '''
        if set(columns) != set(self.columns):
            raise ValueError(f'{type(self).__name__} records {list(self.columns)}; got {sorted(columns)}.')
        time = np.asarray(time, float)
        values = [np.asarray(columns[c], float) for c in self.columns]
        if any(len(v) != len(time) for v in values):
            raise ValueError('time and the other columns must have the same length.')
        if (np.diff(time) <= 0).any():
            raise ValueError('the times of a visit must be increasing.')
        both = np.vstack([self._table, np.column_stack([time, *values])])
        self._table = both[np.argsort(both[:, 0], kind='stable')]

    def lookup(self, time):
        '''
        The recorded columns at `time` (days), as a tuple of arrays in the order of `columns`.

        Raises
        ------
        ValueError
            If nothing has been recorded, or any time is not one that `record` stored: it says how many. There is no
            interpolating, because a wrong guess would be silent.
        '''
        time = np.asarray(time, float)
        have = self._table[:, 0]
        if not len(have):
            raise ValueError('no visits have been recorded.')
        n = len(have)
        i = np.searchsorted(have, time)
        lo, hi = np.clip(i - 1, 0, n - 1), np.clip(i, 0, n - 1)
        near = np.where(np.abs(have[lo] - time) <= np.abs(have[hi] - time), lo, hi)
        bad = np.abs(have[near] - time) > TIME_TOLERANCE
        if bad.any():
            raise ValueError(f'{int(bad.sum())} of {len(time)} times were not recorded '
                             'with add(); the curve is not one that was added.')
        return tuple(self._table[near, 1 + k] for k in range(len(self.columns)))
