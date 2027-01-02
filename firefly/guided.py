'''
Guided sampling (ADR 0096): nested sampling of the same posterior, told beforehand where it lies.

Nested sampling starts from the whole prior and spends most of its time narrowing it. Here an optimiser finds the peak first, the prior is
replaced by a mixture of itself and Gaussians about that peak, and the likelihood is divided by what the prior was multiplied with (Petrosyan
and Handley 2022, eq. 13). The product, and so the posterior and the evidence, are as they were whatever the guess; a poor guess costs time.

Everything is done in TransitFit's unit cube, where the prior is flat. `GuidedSampler` has the two things that TransitFit uses of a dynesty
sampler, `run_nested` and `results`, and takes its place in `transitfit.retriever` (`install`), here and in every worker process.
'''
import contextlib
import os
import types

import dynesty
import numpy as np
from scipy.special import logsumexp, ndtri

ENV = 'FIREFLY_GUIDED'              # says to the worker processes that the run is guided
SCALES = (1.3, 3.0)                 # the widths of the two Gaussians, in those of the peak
SHARES = (0.65, 0.25)               # and their shares of the prior volume; the rest stays with the prior itself
LOOSE = 0.2                         # a parameter whose width in the cube is over this is left with its flat prior
LOWER_PEAK = 3.0                    # a run which finds a log likelihood this much above its guess shows that the guess was on a lower peak
NO_TRANSIT = -4e6                   # TransitFit takes 5e6 from the log likelihood for a curve whose model has no transit
EDGE = 1e-9


def starts(logl, n, rng, keep=3):
    '''The best `keep` points of two sweeps of each parameter and of random points: an orbit in the middle of a wide prior can miss the star.'''
    def sweep(x, values):
        out = []
        for i in range(n):
            for v in values:
                out.append(x.copy())
                out[-1][i] = v
        return out
    middle = np.full(n, 0.5)
    points = [middle] + sweep(middle, (.03, .1, .2, .3, .7, .8, .9, .97, .99))
    scored = [(logl(x), k, x) for k, x in enumerate(points)]
    more = sweep(max(scored)[2], (.03, .1, .2, .3, .4, .6, .7, .8, .9, .97)) + list(0.5 + (rng.random((200, n)) - 0.5) * 0.6)
    scored += [(logl(x), len(points) + k, x) for k, x in enumerate(more)]
    return [x for _, _, x in sorted(scored, reverse=True)[:keep]]


def climb(logl, x, rounds=60):
    '''
    The peak of `logl` uphill of `x` by damped Newton steps on finite differences. Returns (where, the matrix of second derivatives there with its
    sign changed, the value). The step of each parameter is the one which changes `logl` by about 1, as their scales differ by a thousand times.
    '''
    n, x = len(x), np.clip(x, EDGE, 1 - EDGE)
    best, h, unit = logl(x), np.full(n, 1e-2), np.eye(n)
    for _ in range(rounds):
        for i in range(n):
            for _ in range(12):
                d = max(abs(logl(np.clip(x + s * h[i] * unit[i], EDGE, 1 - EDGE)) - best) for s in (1, -1))
                if d > 4 and h[i] > 1e-7:
                    h[i] /= 2.5
                elif d < 0.3 and h[i] < 0.2:
                    h[i] *= 2
                else:
                    break

        def at(z):
            return logl(np.clip(x + h * z, EDGE, 1 - EDGE))
        up, down = np.array([at(e) for e in unit]), np.array([at(-e) for e in unit])
        slope, H = (up - down) / 2, np.diag(up + down - 2 * best)
        for i in range(n):
            for j in range(i):
                H[i, j] = H[j, i] = (at(unit[i] + unit[j]) - up[i] - up[j] + at(-unit[i] - unit[j]) - down[i] - down[j] + 2 * best) / 2
        w, V = np.linalg.eigh(-H)
        tries = [np.clip(x + h * (V @ ((V.T @ slope) / (np.abs(w) + damp))), 1e-6, 1 - 1e-6) for damp in 10. ** np.arange(-3, 5)]
        value, k = max((logl(t), k) for k, t in enumerate(tries))
        gain = value - best
        if gain > 0:
            x, best = tries[k], value
        if gain < 0.05:
            break
    return x, (V * np.maximum(w, 1e-4)) @ V.T / np.outer(h, h), best


class Guide:
    '''
    The mixture that stands in for the flat prior of the cube. `x(w)` turns n + 1 uniform numbers into a point (the last says which part of the
    mixture it is from) and `logdensity(x)` is the density there. Parameters that the data hardly hold are left flat, and the Gaussians of the
    others follow them.
    '''

    def __init__(self, centre, precision):
        loose = np.sqrt(np.diag(np.linalg.inv(precision))) > LOOSE
        self.centre, self.free, self.held = centre, np.flatnonzero(loose), np.flatnonzero(~loose)
        cov = np.linalg.inv(precision[np.ix_(self.held, self.held)])
        self.follow = -cov @ precision[np.ix_(self.held, self.free)]
        self.L = np.linalg.cholesky((cov + cov.T) / 2)
        self.inverse = np.linalg.inv(self.L)
        k = len(self.held)
        self.edges = np.cumsum(SHARES)
        self.heights = np.log(SHARES) - np.log(np.diag(self.L)).sum() - k * np.log(SCALES) - 0.5 * k * np.log(2 * np.pi)

    def middle(self, x):
        return self.centre[self.held] + self.follow @ (x[self.free] - self.centre[self.free])

    def x(self, w):
        x, part = np.array(w[:-1]), np.searchsorted(self.edges, w[-1], side='right')
        if part < len(SCALES):
            x[self.held] = self.middle(x) + SCALES[part] * (self.L @ ndtri(np.clip(x[self.held], 1e-15, 1 - 1e-15)))
        return x

    def logdensity(self, x):
        r2 = np.sum((self.inverse @ (x[self.held] - self.middle(x))) ** 2)
        return logsumexp(np.append(self.heights - 0.5 * r2 / np.square(SCALES), np.log(1 - sum(SHARES))))


class Transform:
    '''The prior transform that dynesty is given: the point in the cube, and the number that chose the part, which dynesty asks to have back.'''

    def __init__(self, guide):
        self.guide = guide

    def __call__(self, w):
        return np.append(self.guide.x(w), w[-1])


class LogLikelihood:
    '''The likelihood that dynesty is given: the original divided by the mixture's density, and nothing outside the cube. Picklable if its parts are.'''

    def __init__(self, loglikelihood, prior_transform, guide):
        self.loglikelihood, self.prior_transform, self.guide = loglikelihood, prior_transform, guide

    def __call__(self, v):
        x = v[:-1]
        if np.any(x <= 0) or np.any(x >= 1):
            return -1e300
        return float(self.loglikelihood(self.prior_transform(x))) - self.guide.logdensity(x)


class GuidedSampler:
    '''Stands in for dynesty's NestedSampler: made with the same arguments, run with `run_nested` and read through `results`.'''

    def __init__(self, loglikelihood, prior_transform, ndim, **options):
        self.loglikelihood, self.prior_transform, self.ndim, self.options = loglikelihood, prior_transform, ndim, options
        self.sampler, self.guide = None, None

    def inside(self, x):
        '''The original log likelihood at a point of the cube.'''
        value = float(self.loglikelihood(self.prior_transform(np.asarray(x, float))))
        return value if np.isfinite(value) else -1e300

    def ordinary(self, why, **run):
        print(f'Guided sampling: {why}, so the ordinary sampler is used.')
        self.guide = None
        self.sampler = dynesty.NestedSampler(self.loglikelihood, self.prior_transform, self.ndim, **self.options)
        self.sampler.run_nested(**run)

    def run_nested(self, **run):
        points = starts(self.inside, self.ndim, np.random.default_rng(0))
        for attempt in range(2):
            try:
                peak, precision, top = max((climb(self.inside, x) for x in points), key=lambda r: r[2])
                guide = Guide(peak, precision)
            except (np.linalg.LinAlgError, ValueError) as e:
                return self.ordinary(f'no guess could be made ({type(e).__name__})', **run)
            if top < NO_TRANSIT:
                return self.ordinary('no peak with a transit in every lightcurve was found', **run)
            self.guide = guide
            self.sampler = dynesty.NestedSampler(LogLikelihood(self.loglikelihood, self.prior_transform, guide), Transform(guide), self.ndim + 1, **self.options)
            self.sampler.run_nested(**run)
            x, logl, _ = self.original()
            higher = logl.max() - top
            if higher <= LOWER_PEAK:
                print(f'Guided sampling: {self.ndim} parameters, {len(guide.free)} left flat.')
                return None
            print(f'Guided sampling: the run found a log likelihood {higher:.1f} above the guess, which was on a lower peak.')
            points = [x[np.argmax(logl)]]
        return self.ordinary('the guess was on a lower peak twice', **run)

    def original(self):
        '''(points in the cube, original log likelihoods, log weights) of the run, without the points outside the cube, which have no weight.'''
        r = self.sampler.results
        x = r.samples[:, :-1]
        good = np.all((x > 0) & (x < 1), axis=1)
        x = x[good]
        return x, r.logl[good] + np.array([self.guide.logdensity(p) for p in x]), r.logwt[good]

    @property
    def results(self):
        '''The results in terms of the original problem; its samples are physical values, as TransitFit expects.'''
        r = self.sampler.results
        if self.guide is None:
            return r
        x, logl, logwt = self.original()
        return types.SimpleNamespace(samples=np.array([self.prior_transform(p) for p in x]), logl=logl, logwt=logwt, logz=r.logz, logzerr=r.logzerr, niter=r.niter, ncall=r.ncall)


def install(retriever):
    '''Give TransitFit's module the guided sampler if this run asks for it. Called in every process that samples.'''
    if os.environ.get(ENV):
        retriever.NestedSampler = GuidedSampler


@contextlib.contextmanager
def guided(wanted):
    '''For the length of the block TransitFit samples with a guide, in this process and in those it starts, if `wanted`.'''
    if not wanted:
        yield
        return
    from .transitfit import retriever
    real, before = retriever.NestedSampler, os.environ.get(ENV)
    os.environ[ENV] = '1'
    install(retriever)
    try:
        yield
    finally:
        retriever.NestedSampler = real
        if before is None:
            os.environ.pop(ENV, None)
        else:
            os.environ[ENV] = before
