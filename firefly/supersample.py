"""
Exposure smearing for long-cadence curves (ADR 0028).

TransitFit builds `batman.TransitModel(params, times)` without an exposure time, so a 30 minute
Kepler or K2 point is modelled as an instant. That biases the depth and shape of the transit
(Yang et al., arXiv:2409.07865, citing Kipping 2010) and so Rp/R*, a/R* and the inclination. batman
can integrate over the exposure with `supersample_factor` and `exp_time`; `supersampled()` makes
TransitFit use them for the curves that need it, and only while it is active.
"""
import sys
from contextlib import contextmanager
from math import ceil

import batman
import numpy as np

# A curve is smeared when its median time step is at least this long (days). Kepler and K2 long
# cadence is 1765.5 s (Koch et al., arXiv:1001.0268), TESS is 120 s, and JWST and the short
# cadence missions are shorter. Ground curves are rarely this slow; if one is, it is smeared too.
MIN_STEP = 10 / 1440

# Each sub-exposure is at most this long (days): Yang et al. state that a 2 minute cadence adds no
# parameter uncertainty to TESS curves.
SUB_STEP = 2 / 1440


def exposure_of(times):
    '''
    The exposure of one curve taken as its median time step, in days. `times` is the array of
    the curve's times in days. Returns a float, 0 for fewer than two points.
    '''
    times = np.sort(np.asarray(times, dtype=float))
    return float(np.median(np.diff(times))) if len(times) > 1 else 0.


def factor_for(exposure):
    '''
    The batman supersample factor for an exposure in days: 1 (no smearing) below MIN_STEP, else
    enough sub-steps that each is at most SUB_STEP. Returns an int.
    '''
    if exposure < MIN_STEP:
        return 1
    return max(2, ceil(exposure / SUB_STEP - 1e-6))


class _Batman:
    '''Stands in for the batman module inside TransitFit; only TransitModel differs.'''

    def __getattr__(self, name):
        return getattr(batman, name)

    @staticmethod
    def TransitModel(params, t, *args, **kwargs):
        '''batman.TransitModel with the exposure set from the curve's own time step.'''
        exposure = exposure_of(t)
        n = factor_for(exposure)
        if n > 1 and 'supersample_factor' not in kwargs and not args[3:]:
            kwargs.update(supersample_factor=n, exp_time=exposure)
        return batman.TransitModel(params, t, *args, **kwargs)


@contextmanager
def supersampled():
    '''
    Within the block every TransitFit module that uses batman models long-cadence curves as
    integrated over their exposure. The modules are put back on exit. Models are made in the
    calling process (retriever.py builds the LikelihoodCalculator there), so worker processes get
    the finished models.
    '''
    proxy = _Batman()
    changed = [m for name, m in list(sys.modules.items())
               if name.startswith('transitfit') and getattr(m, 'batman', None) is batman]
    for m in changed:
        m.batman = proxy
    try:
        yield len(changed)
    finally:
        for m in changed:
            m.batman = batman
