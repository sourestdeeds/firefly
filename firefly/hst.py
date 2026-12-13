"""
The systematics of HST WFC3/IR spatial-scan light curves (ADR 0011).

The model is Eq. 29 of Hayes et al., arXiv:2103.12139 (the TransitFit paper):

    F_sys = (S + v1 t_visit + v2 t_visit^2) (1 - exp(-a t_orb - b))

with S = 1 for forward scans and s for reverse scans, t_visit the time since the start
of the visit and t_orb the time since the start of the exposure's HST orbit, both in days.
"""
import numpy as np

# TransitFit takes one [low, high] pair for all the coefficients of a model (its Retriever
# rejects a pair each), so the five coefficients are fitted as q in [-1, 1] and mapped
# linearly (ADR 0011): uniform priors stay uniform and a and b stay non-negative, so
# F_sys stays positive. The real WASP-43 b visit fits to s 1.0022, a 271 per day, b 6.3.
WFC3_LIMITS = [-1, 1]
S_SCALE, A_SCALE, B_SCALE = 0.1, 500., 10.
# TransitFit's custom model: indices (1-based) of the coefficients shared globally, within
# a filter and within an epoch. Any coefficient left out of a list is shared by every curve,
# so all five are listed: each visit has its own ramps and scan offset.
WFC3_SHARING = [list(range(1, 6))] * 3
# Times that differ by less than this (days, about 9 ms) are the same exposure
TIME_TOLERANCE = 1e-7


def coefficients(q):
    '''
    The coefficients (s, v1, v2, a, b) of Eq. 29 from the fitted q0 to q4, each in
    [-1, 1]: s = 1 + 0.1 q0, v1 = q1, v2 = q2, a = 500 (q3 + 1) per day and
    b = 10 (q4 + 1). Returns a tuple.
    '''
    q0, q1, q2, q3, q4 = q
    return 1 + S_SCALE * q0, q1, q2, A_SCALE * (q3 + 1), B_SCALE * (q4 + 1)


def orbit_index(time):
    '''
    The HST orbit of each exposure of one visit.

    `time` is an increasing array of times in days. A new orbit starts where the step
    is more than twice the median step (the gap while the target is occulted), as in
    upstream TransitFit's hst.py. Returns an int array, 0 for the first orbit.
    '''
    time = np.asarray(time, float)
    if len(time) < 2:
        return np.zeros(len(time), int)
    new = np.diff(time) > 2 * np.median(np.diff(time))
    return np.concatenate([[0], np.cumsum(new)]).astype(int)


def usable(time):
    '''
    Which exposures of one visit the paper kept: all but the first orbit and the first
    exposure of each later orbit. `time` is an increasing array of times in days.
    Returns a boolean array.
    '''
    orbit = orbit_index(time)
    first = np.concatenate([[True], np.diff(orbit) > 0]) if len(orbit) else orbit.astype(bool)
    return (orbit >= 1) & ~first


def visit_structure(time):
    '''
    The structure of one whole visit. `time` is an increasing array of times in days.
    Returns (t_visit, t_orb, keep): the time since the first exposure, the time since
    the first exposure of the exposure's orbit, and which exposures the paper kept
    (see `usable`).
    '''
    time = np.asarray(time, float)
    orbit = orbit_index(time)
    start = np.array([time[orbit == k].min() for k in range(orbit.max() + 1)]) \
        if len(time) else np.array([])
    return time - (time[0] if len(time) else 0.), time - start[orbit], usable(time)


class Wfc3Systematics:
    '''
    TransitFit's custom detrending function for WFC3 visits: Eq. 29, divided out of
    the flux.

    TransitFit calls it as f(lightcurve, q0, q1, q2, q3, q4, t0, P) (`coefficients`
    maps q to the paper's) and compares the returned flux with the transit model. The
    time in the visit and in the orbit and the scan direction of each exposure are not
    in the curve, so they are looked up by time in a table filled with `add` from the
    whole visit, before any exposures are dropped. It is a class so that it pickles
    for `nprocs > 1`.

    TransitFit divides the flux but not its error by the model, so the errors are off
    by the factor F_sys, within about 0.2% for the coefficients of the real visit.
    '''

    def __init__(self):
        self._table = np.empty((0, 4))      # time, scan, t_visit, t_orb

    def add(self, time, scan):
        '''
        Record one whole visit: `time` (days, increasing) and `scan` (1 forward, -1
        reverse), equal-length arrays of every exposure including those the paper
        drops. Returns the boolean array of the exposures it kept.

        Raises
        ------
        ValueError
            If the lengths differ, a scan value is not 1 or -1, or the times are not
            increasing.
        '''
        time, scan = np.asarray(time, float), np.asarray(scan, float)
        if len(time) != len(scan):
            raise ValueError('time and scan must have the same length.')
        if not np.isin(scan, (1, -1)).all():
            raise ValueError(f'scan directions must be 1 (forward) or -1 (reverse); got '
                             f'{sorted(set(scan.tolist()))}.')
        if (np.diff(time) <= 0).any():
            raise ValueError('the times of a visit must be increasing.')
        t_visit, t_orb, keep = visit_structure(time)
        both = np.vstack([self._table, np.column_stack([time, scan, t_visit, t_orb])])
        self._table = both[np.argsort(both[:, 0], kind='stable')]
        return keep

    def lookup(self, time):
        '''
        The recorded (scan, t_visit, t_orb) arrays of `time` (days). Raises
        ValueError, naming how many, if any time is not one that `add` recorded: a
        wrong guess would be silent, so there is no interpolating.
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
        return self._table[near, 1], self._table[near, 2], self._table[near, 3]

    @staticmethod
    def systematics(t_visit, t_orb, scan, s, v1, v2, a, b):
        '''
        Eq. 29: arrays of time in the visit and in the orbit (days) and scan direction
        (1 or -1), and the five coefficients. Returns the array F_sys.
        '''
        S = np.where(np.asarray(scan) == -1, s, 1.0)
        return (S + v1 * t_visit + v2 * t_visit ** 2) * (1 - np.exp(-a * t_orb - b))

    def __call__(self, lightcurve, q0, q1, q2, q3, q4, t0, P):
        '''
        The flux of `lightcurve` (a TransitFit LightCurve of one visit) with Eq. 29
        divided out, for the fitted q0 to q4. `t0` and `P` are passed by TransitFit
        and unused.
        '''
        scan, t_visit, t_orb = self.lookup(lightcurve.times)
        return lightcurve.flux / self.systematics(
            t_visit, t_orb, scan, *coefficients((q0, q1, q2, q3, q4)))


def trim_visit(model, time, flux, error, scan, where):
    '''
    One whole visit, trimmed as the paper trimmed it (ADR 0011): the visit is recorded with `model` (a
    Wfc3Systematics) first, so that its scan directions and orbit structure are known for every exposure, and then
    the first orbit and the first exposure of each later orbit are dropped. `time`, `flux`, `error` and `scan` are
    equal-length arrays of the whole visit and `where` names it in an error. Returns (dict of time, flux and error of
    the exposures kept, number dropped).

    Raises
    ------
    ValueError
        If a scan value is not 1 or -1, the times do not increase, or nothing is left once the first orbit is dropped
        (a visit needs two orbits). The message starts with `where`.
    '''
    try:
        keep = model.add(time, scan)
    except ValueError as e:
        raise ValueError(f'{where}: {e}')
    if not keep.any():
        raise ValueError(f'{where}: no exposures are left after dropping the first orbit and the first exposure of '
                         'each later orbit; the visit needs at least two orbits.')
    arrays = dict(time=np.asarray(time), flux=np.asarray(flux), error=np.asarray(error))
    return {k: v[keep] for k, v in arrays.items()}, int((~keep).sum())
