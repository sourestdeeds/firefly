"""
Noise that is correlated in time inside TransitFit's likelihood (ADR 0081), as firefly/supersample.py does it for long exposures: replaced only while a fit runs, and TransitFit itself unchanged.

`Correlated` lets TransitFit work out its own value for independent points and adds what the slow noise of the curves changes, so that without any it is TransitFit's to the last digit.
"""
import json
import os
from contextlib import contextmanager

import numpy as np
from transitfit._likelihood import LikelihoodCalculator

from . import supersample
from .analysis.noise import Slow

ENV = 'FIREFLY_NOISE'


class _Remember:
    '''A batman model or a TransitFit light curve that keeps what `method` returned last; everything else is the original's.'''

    def __init__(self, original, method):
        self.original, self.method, self.last = original, method, None

    def __getattr__(self, name):
        if name.startswith('__') or name in ('original', 'method', 'last'):         # while it is unpickled in a worker nothing is set yet
            raise AttributeError(name)
        found = getattr(self.original, name)
        return self._kept if name == self.method else found

    def _kept(self, *args, **kwargs):
        self.last = getattr(self.original, self.method)(*args, **kwargs)
        return self.last


def settings():
    '''The curves with slow noise of this run, read from the environment: a list of dicts with the `filter`, `start`, `end`, `points`, `alone` in its filter, `amplitude` and `steepness`.'''
    try:
        return json.loads(os.environ.get(ENV, '[]'))
    except ValueError:
        return []


def strength_of(curve, known):
    '''
    (amplitude, steepness) of a TransitFit light curve among `known` (what `settings` returns), or None. It is found by its filter and time. A folded curve has other times: if its filter has one curve
    only it is that one; if more were laid over each other their noise is no longer that of any, and there is none.
    '''
    mine = [k for k in known if k['filter'] == curve.filter_idx]
    if len(mine) == 1 and mine[0]['alone']:
        return mine[0]['amplitude'], mine[0]['steepness']
    middle = float(np.median(curve.times))
    for k in mine:
        if k['start'] <= middle <= k['end'] and len(curve.times) <= k['points']:
            return k['amplitude'], k['steepness']
    return None


class Correlated(LikelihoodCalculator):
    '''TransitFit's likelihood with the slow noise of the curves that have any.'''

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.slow, known = {}, settings()
        if self.fit_ttv_taylor or not known:
            return
        self.lightcurves = self.lightcurves.copy()                  # the array is TransitFit's own; the curves in it stay as they are
        for i in np.ndindex(self.lightcurves.shape):
            curve = self.lightcurves[i]
            found = None if curve is None else strength_of(curve, known)
            if found and found[0] > 0:
                self.slow[i] = Slow(curve.times, *found, baseline=not (self.priors.detrend or self.priors.normalise))        # the folded curves: their baseline was taken out by the first fits
                self.lightcurves[i] = _Remember(curve, 'detrend_flux')
                self.batman_models.set_value(_Remember(self.batman_models[i], 'light_curve'), *i)

    def find_likelihood(self, params):
        '''As TransitFit's; a model without a transit keeps TransitFit's penalty and nothing else.'''
        total = super().find_likelihood(params)
        for i, slow in self.slow.items():
            model, (flux, error) = self.batman_models[i].last, self.lightcurves[i].last
            if np.isclose(model, 1, atol=0., rtol=1e-7).all():
                continue
            white = error ** 2 + ((params['escale'][i] * model) ** 2 if self.priors.error_scaling else 0.)
            total -= 0.5 * slow.extra(model - flux, white)
        return total


def run_batch(x):
    '''TransitFit's per-batch function with the slow noise on, and the smearing too if the run has any: at the top level, so that a spawned worker can import it.'''
    with correlated():
        return supersample.run_batch(x) if os.environ.get(supersample.ENV) else supersample.ORIGINAL_RUN_BATCH(x)


@contextmanager
def correlated(curves=None):
    '''Within the block TransitFit allows for the slow noise of `curves` (see `settings`; None in a worker, which reads what the parent set). Everything is put back on exit.'''
    import transitfit.retriever as retriever
    before, original, run = os.environ.get(ENV), retriever.LikelihoodCalculator, retriever._run_batch
    if curves is not None:
        os.environ[ENV] = json.dumps(curves)
    retriever.LikelihoodCalculator, retriever._run_batch = Correlated, run_batch
    try:
        yield
    finally:
        retriever.LikelihoodCalculator, retriever._run_batch = original, run
        if curves is not None:
            os.environ.pop(ENV, None) if before is None else os.environ.__setitem__(ENV, before)
