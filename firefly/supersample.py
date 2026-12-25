"""
Exposure smearing for long-cadence curves (ADR 0028).

TransitFit builds `batman.TransitModel(params, times)` without an exposure time, so a 30 minute
Kepler or K2 point is modelled as an instant. That biases the depth and shape of the transit
(Yang et al., arXiv:2409.07865, citing Kipping 2010) and so Rp/R*, a/R* and the inclination. batman
can integrate over the exposure with `supersample_factor` and `exp_time`; `supersampled()` makes
TransitFit use them for the filters whose mission names an exposure, and only while it is active.

The exposure is given per TransitFit filter, never guessed from the times: after TransitFit folds a
filter's epochs the median step of the folded curve is a few seconds, not the cadence.
"""
import json
import os
import sys
from contextlib import contextmanager

import batman

ENV = 'FIREFLY_EXPOSURES'

# The factor is chosen by Kipping's criterion (arXiv:1004.3741, Sec. 3.3): the model's own error from integrating a
# finite number of sub-exposures must be below the observational uncertainty; here below FRACTION of it, at the worst
# of several phasings of the points against the transit. The error falls as 1/N^2 and depends on the depth, the
# ingress duration and the exposure, so the factor depends on the transit, not only on the exposure.
# An exposure no longer than this is never smeared (TESS 120 s, Kepler short cadence, JWST): the model error is far below the noise there.
MIN_EXPOSURE = 2 / 1440
FRACTION = 0.5
LADDER = (1, 3, 5, 7, 9, 11, 15, 21, 31, 41, 61, 81, 101)
REFERENCE = 400                   # sub-exposures of the model the others are compared with
PHASES = 13                       # offsets of the sampling grid against the transit that are tried
DEFAULT = (0.45, 0.2)             # quadratic limb darkening used for the estimate when none is given
FALLBACK = 15                     # used if the transit cannot be set up (an unusual prior); a statement is printed

_curves = []            # the light curves of the model being built, for the proxy to look up by identity


def spread(exposure, n):
    '''
    The exp_time that makes batman's `n` sub-exposures the middles of `n` equal slices of `exposure`. batman puts them at linspace(-exp_time/2, exp_time/2, n), so that with the
    exposure itself both ends are included and the mean is over too wide a box: by (n+1)/(n-1) in its variance (ADR 0028, amended 2026-12-23).
    '''
    return exposure * (n - 1) / n


def required_factor(exposure, cadence, period, k, a_over_rstar, inc, sigma, u=DEFAULT, fraction=FRACTION):
    '''
    The smallest batman supersample factor on LADDER whose model differs from a REFERENCE-sub-exposure model by at
    most `fraction` x `sigma` at every point, for the worst of PHASES placements of a grid of points every `cadence`
    days, each integrated over `exposure` days. The transit is a circular orbit of period `period` (d) with radius
    ratio `k`, a/R* `a_over_rstar`, inclination `inc` (degrees) and quadratic limb darkening `u`; `sigma` is the
    flux error of one point relative to the flux. Returns an int (the last rung if none is good enough).
    '''
    import numpy as np
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = 0., period, k, a_over_rstar, inc, 0., 90., 'quadratic', list(u)
    half = 0.75 * period / (np.pi * a_over_rstar) * (1 + k) + exposure          # a little more than the transit
    base = np.arange(-half, half, cadence)
    worst = {n: 0. for n in LADDER}
    for shift in np.linspace(0, cadence, PHASES, endpoint=False):
        t = base + shift
        reference = batman.TransitModel(p, t, supersample_factor=REFERENCE, exp_time=spread(exposure, REFERENCE)).light_curve(p)
        for n in LADDER:
            model = batman.TransitModel(p, t, supersample_factor=n, exp_time=spread(exposure, n) if n > 1 else 0.).light_curve(p) \
                if n > 1 else batman.TransitModel(p, t).light_curve(p)
            worst[n] = max(worst[n], float(np.abs(model - reference).max()))
    for n in LADDER:
        if worst[n] <= fraction * sigma:
            return n
    return LADDER[-1]


def factor_for(exposure):
    '''
    The factor when nothing is known of the transit: FALLBACK for an exposure that matters, 1 for none. Only the
    default of `settings()` and a stand-in for tests; a run uses `required_factor`.
    '''
    return FALLBACK if exposure and exposure > MIN_EXPOSURE else 1


def settings():
    '''{TransitFit filter index: (exposure in days, supersample factor)} for this run, read from the environment.'''
    try:
        raw = json.loads(os.environ.get(ENV, '{}'))
    except ValueError:
        return {}
    out = {}
    for key, value in raw.items():
        exposure, n = (value, None) if not isinstance(value, (list, tuple)) else value
        out[int(key)] = (float(exposure), int(n) if n else factor_for(float(exposure)))
    return out


def exposures():
    '''{TransitFit filter index: exposure in days} for this run (see settings).'''
    return {k: v[0] for k, v in settings().items()}


class _Batman:
    '''Stands in for the batman module inside TransitFit; only TransitModel differs.'''

    def __getattr__(self, name):
        return getattr(batman, name)

    @staticmethod
    def TransitModel(params, t, *args, **kwargs):
        '''
        batman.TransitModel, integrated over the exposure of the filter that owns the curve whose
        times are `t` (found by identity among the curves being built). Other curves are unchanged.
        '''
        exposure, n = None, 1
        for lc in _curves:
            if lc is not None and lc.times is t:
                exposure, n = settings().get(lc.filter_idx, (None, 1))
                break
        n = n if exposure else 1
        if n > 1 and 'supersample_factor' not in kwargs and not args[3:]:
            kwargs.update(supersample_factor=n, exp_time=spread(exposure, n))
        return batman.TransitModel(params, t, *args, **kwargs)


def run_batch(x):
    '''
    TransitFit's per-batch function, run in the pool's worker processes, with the smearing on. It is a
    top-level function of this module so that a spawned worker can import it, which a patch made in
    the parent process would not reach.
    '''
    with supersampled():
        return ORIGINAL_RUN_BATCH(x)


def _original():
    from .transitfit import retriever
    return retriever._run_batch


ORIGINAL_RUN_BATCH = _original()        # captured before anything is patched, in every process


def _remembering(original):
    '''
    `original` with the light curves in its first argument noted while it runs, so that the models it
    builds are matched to their curves. Used on the places where TransitFit builds a model at a curve's
    own times: the likelihood, and the fitted curve it writes out (which Firefly's density plots read).
    The dense grids it draws for plots are not curves and stay unsmeared.
    '''
    def wrapper(*args, **kwargs):
        first = next((a for a in args if hasattr(a, 'flatten') or isinstance(a, (list, tuple))), None)
        if first is not None:
            _curves[:] = list(first.flatten()) if hasattr(first, 'flatten') else list(first)
        return original(*args, **kwargs)
    return wrapper


def _targets():
    '''(owner, attribute) of each TransitFit function that builds models at curve times.'''
    from .transitfit import io as tfio
    from .transitfit import _likelihood as likelihood
    from .transitfit import output_handler as handler
    return [(likelihood.LikelihoodCalculator, '__init__'), (handler.OutputHandler, '_initialise_batman'),
            (tfio, 'save_final_light_curves')]


@contextmanager
def supersampled(filter_exposures=None):
    '''
    Within the block TransitFit integrates the models of the filters in `filter_exposures` (a dict of
    filter index to exposure in days) over their exposure. The exposures are kept in the environment
    so that worker processes see them; pass None inside a worker to use what the parent set. Everything
    is put back on exit. Yields the number of TransitFit modules patched.
    '''
    from . import transitfit
    from .transitfit import retriever
    previous = os.environ.get(ENV)
    if filter_exposures is not None:
        os.environ[ENV] = json.dumps({str(k): v for k, v in filter_exposures.items()})
    proxy, real = _Batman(), batman          # `real`: what is put back, whatever this module's `batman` is by then
    changed = [m for name, m in list(sys.modules.items())
               if name.startswith(transitfit.__name__ + '.') and getattr(m, 'batman', None) is batman]
    for m in changed:
        m.batman = proxy
    run = retriever._run_batch
    originals = [(owner, name, getattr(owner, name)) for owner, name in _targets()]
    for owner, name, original in originals:
        setattr(owner, name, _remembering(original))
    retriever._run_batch = run_batch if run is not run_batch else run
    try:
        yield len(changed)
    finally:
        for owner, name, original in originals:
            setattr(owner, name, original)
        retriever._run_batch = run
        for m in changed:
            m.batman = real
        _curves.clear()
        if filter_exposures is not None:
            if previous is None:
                os.environ.pop(ENV, None)
            else:
                os.environ[ENV] = previous
