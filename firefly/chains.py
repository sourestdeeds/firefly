'''
Markov chains in place of nested sampling (ADR 0097): `sampler='chains'`.

An optimiser finds the peak of the posterior, and four chains explore from different places near it until they agree and hold enough
independent samples. Everything is done in TransitFit's unit cube, where the prior is flat, so that the posterior there is the likelihood.
`ChainSampler` has the two things TransitFit uses of a dynesty sampler, `run_nested` and `results`, and takes its place in
`transitfit.retriever` (`install`), here and in every worker process.
'''
import contextlib
import os
import types

import dynesty
import numpy as np

ENV = 'FIREFLY_CHAINS'              # says to the worker processes that the run uses chains
CHAINS = 4
WARM = (100, 200, 400, 800)         # steps of each chain in the rounds of the warm-up, for each parameter
ROUND = 800                         # and in each round after it
ROUNDS = 80                         # the most rounds before nested sampling takes over
AGREE = 1.01                        # R-hat, for every parameter
ENOUGH = 2000                       # independent samples of every parameter in all
KEPT = 8000                         # samples given to TransitFit, at most
ACCEPT = 0.234                      # the share of steps to be taken, for many parameters
NO_TRANSIT = -4e6                   # TransitFit takes 5e6 from the log likelihood for a curve whose model has no transit
EDGE = 1e-9


def starts(logl, n, rng, keep=4):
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


def walk(job):
    '''
    One round of one chain. `job` has the likelihood and the prior transform, where the chain is (x, logl), the factor L of the covariance of its
    steps and their size, the number of steps, the seed and whether the size is being learned.
    Returns where it ended, its samples (every n-th step) with their likelihoods, the size and the share of steps taken.
    '''
    loglikelihood, prior_transform, x, v, L, size, steps, seed, learning = job
    rng, n, taken = np.random.default_rng(seed), len(x), 0
    samples, values = [], []
    for i in range(steps):
        y = x + size * (L @ rng.standard_normal(n))
        chance = 0.0
        if np.all((y > 0) & (y < 1)):
            w = float(loglikelihood(prior_transform(y)))
            if w == w:
                chance = np.exp(min(0.0, w - v))
                if rng.random() < chance:
                    x, v, taken = y, w, taken + 1
        if learning:
            size *= np.exp((chance - ACCEPT) / (1 + i) ** 0.6)
        if i % n == n - 1:
            samples.append(x)
            values.append(v)
    return x, v, np.array(samples), np.array(values), size, taken / steps


def r_hat(chains):
    '''The worst R-hat of the parameters, each chain cut in two halves: how much wider all of them together are than one.'''
    half = min(len(c) for c in chains) // 2
    parts = np.array([p for c in chains for p in (c[:half], c[-half:])])
    within = parts.var(axis=1, ddof=1).mean(axis=0)
    return float(np.sqrt(1 - 1 / half + parts.mean(axis=1).var(axis=0, ddof=1) / np.maximum(within, 1e-300)).max())


def independent(chains):
    '''The fewest independent samples that the chains together hold of any parameter, from how long each remembers where it was.'''
    total = np.zeros(chains[0].shape[1])
    for c in chains:
        m = len(c)
        F = np.fft.rfft(c - c.mean(axis=0), 2 * m, axis=0)
        memory = np.fft.irfft(F * np.conj(F), axis=0)[:m]
        memory = memory / np.maximum(memory[0], 1e-300)
        time = 2 * np.cumsum(memory, axis=0) - 1
        for i in range(c.shape[1]):
            window = np.flatnonzero(np.arange(m) > 5 * time[:, i])
            total[i] += m / max(time[window[0] if len(window) else -1, i], 1.0)
    return float(total.min())


class ChainSampler:
    '''Stands in for dynesty's NestedSampler: made with the same arguments, run with `run_nested` and read through `results`.'''

    def __init__(self, loglikelihood, prior_transform, ndim, **options):
        self.loglikelihood, self.prior_transform, self.ndim, self.options = loglikelihood, prior_transform, ndim, options
        self.pool, self.rng = options.get('pool'), options.get('rstate') or np.random.default_rng()
        self.sampler, self.found, self.calls = None, None, 0

    def inside(self, x):
        '''The log likelihood at a point of the cube.'''
        value = float(self.loglikelihood(self.prior_transform(np.asarray(x, float))))
        return value if np.isfinite(value) else -1e300

    def nested(self, why, **run):
        print(f'Chains: {why}, so nested sampling is used.')
        self.sampler = dynesty.NestedSampler(self.loglikelihood, self.prior_transform, self.ndim, **self.options)
        self.sampler.run_nested(**run)

    def together(self, places, factor, size, steps, learning):
        '''A round of every chain, side by side if TransitFit gave a pool.'''
        jobs = [(self.loglikelihood, self.prior_transform, x, v, factor, size, steps, int(self.rng.integers(2 ** 63)), learning) for x, v in places]
        self.calls += steps * len(jobs)
        return list((self.pool.map if self.pool is not None else map)(walk, jobs))

    def run_nested(self, **run):
        n = self.ndim
        try:
            peaks = sorted((climb(self.inside, x) for x in starts(self.inside, n, np.random.default_rng(0), CHAINS)), key=lambda r: -r[2])
            peak, precision, top = peaks[0]
            cov = np.linalg.inv(precision)
            limit = np.minimum(1, 0.2 / np.sqrt(np.diag(cov)))
            cov = cov * np.outer(limit, limit)
            factor = np.linalg.cholesky((cov + cov.T) / 2)
        except (np.linalg.LinAlgError, ValueError) as e:
            return self.nested(f'no start could be found ({type(e).__name__})', **run)
        if top < NO_TRANSIT:
            return self.nested('no peak with a transit in every lightcurve was found', **run)
        places = []
        for k in range(CHAINS):                         # from the different ends of the optimiser, where they are as good, and off to a side
            x, _, v = peaks[k] if peaks[k][2] > top - 2 * n else peaks[0]
            for shrink in (2, 1, .5, .25, .1):
                y = x + shrink * (factor @ self.rng.standard_normal(n))
                w = self.inside(y) if np.all((y > 0) & (y < 1)) else -np.inf
                if w > top - 5 * n:
                    x, v = y, w
                    break
            places.append((x, v))
        bar = dynesty.utils.tqdm.tqdm(total=None) if run.get('print_progress', True) else None
        size, kept, values = 2.38 / np.sqrt(n), [[] for _ in range(CHAINS)], [[] for _ in range(CHAINS)]
        try:
            for k in range(len(WARM) + ROUNDS):
                learning = k < len(WARM)
                out = self.together(places, factor, size, (WARM[k] if learning else ROUND) * n, learning)
                places = [(o[0], o[1]) for o in out]
                if bar is not None:
                    bar.update(CHAINS * (WARM[k] if learning else ROUND) * n)
                if learning:
                    size = float(np.exp(np.mean(np.log([o[4] for o in out]))))
                    cov = np.cov(np.concatenate([o[2][len(o[2]) // 4:] for o in out]).T).reshape(n, n)
                    factor = np.linalg.cholesky(cov + 1e-10 * np.diag(np.diag(cov)) + 1e-24 * np.eye(n))
                    continue
                for c, v, o in zip(kept, values, out):
                    c.append(o[2])
                    v.append(o[3])
                chains = [np.concatenate(c) for c in kept]
                worst, held = r_hat(chains), independent(chains)
                if worst < AGREE and held >= ENOUGH:
                    break
            else:
                return self.nested(f'after {self.calls:,} steps the chains did not agree (R-hat {worst:.3f}, {held:.0f} independent samples)', **run)
        finally:
            if bar is not None:
                bar.close()
        x, logl = np.concatenate(chains), np.concatenate([np.concatenate(v) for v in values])
        print(f'Chains: {n} parameters, {self.calls:,} steps, R-hat {worst:.4f}, {held:.0f} independent samples.')
        every = max(1, int(np.ceil(len(x) / KEPT)))
        self.found = x[::every], logl[::every], peak, top
        return None

    @property
    def results(self):
        '''Equally weighted samples as physical values, and the peak with no weight, for TransitFit's best sample.'''
        if self.found is None:
            return self.sampler.results
        x, logl, peak, top = self.found
        samples = np.array([self.prior_transform(p) for p in np.vstack([x, peak])])
        return types.SimpleNamespace(samples=samples, logl=np.append(logl, top), logwt=np.append(np.zeros(len(x)), -1e3), logz=np.array([np.nan]), logzerr=np.array([np.nan]),
                                     niter=self.calls, ncall=self.calls)


def install(retriever):
    '''Give TransitFit's module the chains if this run asks for them. Called in every process that samples.'''
    if os.environ.get(ENV):
        retriever.NestedSampler = ChainSampler


@contextlib.contextmanager
def chained(wanted):
    '''For the length of the block TransitFit samples with chains, in this process and in those it starts, if `wanted`.'''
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
