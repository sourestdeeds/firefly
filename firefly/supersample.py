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
from math import ceil

import batman

ENV = 'FIREFLY_EXPOSURES'

# Each sub-exposure is at most this long (days): Yang et al. state that a 2 minute cadence adds no
# parameter uncertainty to TESS curves.
SUB_STEP = 2 / 1440

_curves = []            # the light curves of the model being built, for the proxy to look up by identity


def factor_for(exposure):
    '''
    The batman supersample factor for an exposure in days: 1 (no smearing) if it is no longer than
    SUB_STEP, else enough sub-steps that each is at most SUB_STEP. Returns an int.
    '''
    if not exposure or exposure <= SUB_STEP * (1 + 1e-6):
        return 1
    return ceil(exposure / SUB_STEP - 1e-6)


def exposures():
    '''{TransitFit filter index: exposure in days} for this run, read from the environment.'''
    try:
        return {int(k): float(v) for k, v in json.loads(os.environ.get(ENV, '{}')).items()}
    except ValueError:
        return {}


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
        exposure = None
        for lc in _curves:
            if lc is not None and lc.times is t:
                exposure = exposures().get(lc.filter_idx)
                break
        n = factor_for(exposure)
        if n > 1 and 'supersample_factor' not in kwargs and not args[3:]:
            kwargs.update(supersample_factor=n, exp_time=exposure)
        return batman.TransitModel(params, t, *args, **kwargs)


def run_batch(x):
    '''
    TransitFit's per-batch function, run in the pool's worker processes, with the smearing on. It is a
    top-level function of this module so that a spawned worker can import it, which a patch made in
    the parent process would not reach.
    '''
    import transitfit.retriever as retriever
    with supersampled():
        return ORIGINAL_RUN_BATCH(x)


def _original():
    import transitfit.retriever as retriever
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
    import transitfit.io as tfio
    import transitfit._likelihood as likelihood
    import transitfit.output_handler as handler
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
    import transitfit.retriever as retriever
    previous = os.environ.get(ENV)
    if filter_exposures is not None:
        os.environ[ENV] = json.dumps({str(k): v for k, v in filter_exposures.items()})
    proxy = _Batman()
    changed = [m for name, m in list(sys.modules.items())
               if name.startswith('transitfit') and getattr(m, 'batman', None) is batman]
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
            m.batman = batman
        _curves.clear()
        if filter_exposures is not None:
            if previous is None:
                os.environ.pop(ENV, None)
            else:
                os.environ[ENV] = previous
