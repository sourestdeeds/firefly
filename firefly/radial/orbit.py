"""
A Keplerian orbit fitted to radial velocities (ADR 0067).

This file is also run by itself, as a process of its own (`python orbit.py job.npz result.npz`): a sampler that crashes takes that process with it and not
the user's. So it imports numpy, scipy and dynesty and nothing from Firefly.

The model is v = K [cos(nu + w) + e cos w] + an offset for each instrument + a slow trend + the circular orbits of the star's other planets. **w is the argument of
periastron of the star's orbit**, the convention of batman, TransitFit, RadVel and EXOFAST: the transit is at the true anomaly 90 degrees - w, and the velocity falls through it. Some codes give the planet's, 180 degrees
away (Householder and Weiss 2022, arXiv:2212.06966).

Everything the model is linear in (K, the offsets, the trend and the other planets) is marginalised exactly under a Gaussian prior WIDE m/s wide. What is sampled is the
transit time, e, w, a jitter for each instrument and the size of the offset that the velocities of one night share.
"""
import sys

import numpy as np

TWO_PI = 2 * np.pi
WIDE = 1e4                      # m/s: the prior on every linear term, about zero (the offsets: about the instrument's median)
JITTER = (0.05, 200.)           # m/s: the log-uniform prior on each jitter and on the night term
E_MAX = 0.95
NIGHTS = 5                      # nights with two velocities or more of one instrument from which the night term is fitted
DRAWS = 4000                    # posterior draws that are returned


def true_anomaly(M, e):
    '''True anomaly (radians) at the mean anomaly `M` (radians, array) of an orbit of eccentricity `e`, by Newton's method on Kepler's equation.'''
    M = np.mod(M + np.pi, TWO_PI) - np.pi
    E = np.pi * np.sign(M) if e > 0.8 else M + e * np.sin(M)
    for _ in range(60):
        step = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E = E - np.clip(step, -1, 1)
        if np.abs(step).max() < 1e-11:
            break
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def mean_anomaly(nu, e):
    '''Mean anomaly (radians) at the true anomaly `nu`.'''
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    return E - e * np.sin(E)


def unit_velocity(t, P, Tc, e, w):
    '''The velocity of the star for K = 1 at the times `t`, for a transit at `Tc` and w in radians (see the convention above).'''
    nu = true_anomaly(TWO_PI * (t - Tc) / P + mean_anomaly(np.pi / 2 - w, e), e)
    return np.cos(nu + w) + e * np.cos(w)


def stretch(e, w):
    '''g = (1 + e sin w) / sqrt(1 - e^2): the a/R* that a circular transit fit gives over the true one (Dawson and Johnson 2012, Eq. 4 and 5). w in radians.'''
    return (1 + e * np.sin(w)) / np.sqrt(1 - e ** 2)


def nights(t, instrument):
    '''The number of the night and instrument that each velocity belongs to: a new one after a gap of 0.4 d or more in that instrument's velocities.'''
    out, n = np.empty(len(t), int), 0
    for k in np.unique(instrument):
        at = np.flatnonzero(instrument == k)
        at = at[np.argsort(t[at])]
        out[at] = n + np.concatenate([[0], np.cumsum(np.diff(t[at]) > 0.4)])
        n = out[at].max() + 1
    return out


class Orbit:
    '''
    The fit of one planet. `t` (days), `v` and `s` (m/s) are the velocities and their errors, `instrument` a whole number for each; `P` is the period, `Tc` and `Tc_err` the transit time nearest the velocities and its
    error. `trend` is the degree of the slow trend. `others` is a list of (period, transit time or nan, harmonics) of planets whose orbits are marginalised: a circle with a transit time has only an amplitude, one
    without has a sine and a cosine, and 2 harmonics add half the period, for an eccentric one. `eccentric` says whether e and w are fitted or the orbit is a circle.
    '''

    def __init__(self, t, v, s, instrument, P, Tc, Tc_err, trend=0, others=(), eccentric=True):
        self.t, self.v, self.s = (np.asarray(x, float) for x in (t, v, s))
        _, self.i = np.unique(instrument, return_inverse=True)
        self.P, self.Tc, self.Tc_err, self.eccentric = P, Tc, Tc_err, eccentric
        self.instruments = self.i.max() + 1
        self.night = nights(self.t, self.i)
        self.n_nights = self.night.max() + 1
        self.with_night = bool((np.bincount(self.night) > 1).sum() >= NIGHTS)
        x = (self.t - self.t.mean()) / max(np.ptp(self.t), 1e-9)
        columns = [self.i == k for k in range(self.instruments)] + [x ** n for n in range(1, trend + 1)]
        for period, transit, harmonics in others:
            known = np.isfinite(transit)
            phase = TWO_PI * (self.t - (transit if known else self.t.mean())) / period
            columns += [-np.sin(phase)] if known else [np.sin(phase), np.cos(phase)]
            columns += [np.sin(2 * phase), np.cos(2 * phase)] if harmonics > 1 else []
        self.fixed = np.column_stack(columns).astype(float)
        self.r = self.v - np.array([np.median(self.v[self.i == k]) for k in range(self.instruments)])[self.i]
        self.names = ['Tc'] + ['e', 'w'] * eccentric + [f'jitter {k}' for k in range(self.instruments)] + ['night'] * self.with_night

    def transform(self, u):
        '''The unit cube to the parameters, in the order of `names`.'''
        from scipy.special import ndtri
        q = np.exp(np.log(JITTER[0]) + u * np.log(JITTER[1] / JITTER[0]))
        q[0] = self.Tc + self.Tc_err * ndtri(u[0])
        if self.eccentric:
            q[1], q[2] = u[1] * E_MAX, u[2] * TWO_PI
        return q

    def solve(self, q):
        '''(log-likelihood, best linear terms with K first, their covariance) at the parameters `q`, with the linear terms marginalised.'''
        e, w = (q[1], q[2]) if self.eccentric else (0., np.pi / 2)
        jitter = q[3 if self.eccentric else 1:]
        weight = 1 / (self.s ** 2 + jitter[:self.instruments][self.i] ** 2)
        X = np.column_stack([unit_velocity(self.t, self.P, q[0], e, w), self.fixed, self.r])
        G = X.T @ (X * weight[:, None])
        log_det = -np.log(weight).sum()
        if self.with_night:                 # the inverse of (diagonal + a block of night^2 for each night), by Woodbury's identity
            sums = np.array([np.bincount(self.night, weight * x, self.n_nights) for x in X.T])
            total = np.bincount(self.night, weight, self.n_nights)
            G -= (sums / (1 / jitter[-1] ** 2 + total)) @ sums.T
            log_det += np.log1p(jitter[-1] ** 2 * total).sum()
        F = G[:-1, :-1] + np.eye(len(G) - 1) / WIDE ** 2
        best = np.linalg.solve(F, G[:-1, -1])
        value = -0.5 * (G[-1, -1] - G[:-1, -1] @ best + log_det + len(self.r) * np.log(TWO_PI) + np.linalg.slogdet(F)[1] + 2 * len(best) * np.log(WIDE))
        return value, best, F

    def parts(self, q, linear):
        '''For a plot: (the velocities without offsets, trend and other planets, the model of the planet at the same times) at the parameters `q` and linear terms `linear`.'''
        e, w = (q[1], q[2]) if self.eccentric else (0., np.pi / 2)
        return self.r - self.fixed @ linear[1:], linear[0] * unit_velocity(self.t, self.P, q[0], e, w)

    def loglike(self, q):
        '''The marginal log-likelihood at the parameters `q`.'''
        return self.solve(q)[0]

    def run(self, nlive=400, seed=1, dlogz=0.1):
        '''Sample with dynesty. Returns a dict: `names` and `draws` (equal-weight, with K as the first column), `logz`, `logz_err`, `linear` and `best` (the linear terms and the parameters of the likeliest sample).'''
        import dynesty
        rng = np.random.default_rng(seed)
        periodic = [2] if self.eccentric else None
        sampler = dynesty.NestedSampler(self.loglike, self.transform, len(self.names), nlive=nlive, periodic=periodic, sample='rwalk', rstate=rng)
        sampler.run_nested(dlogz=dlogz, print_progress=False)
        r = sampler.results
        weights = np.exp(r.logwt - r.logz[-1])
        keep = r.samples[rng.choice(len(weights), DRAWS, p=weights / weights.sum())]
        K = np.empty(DRAWS)
        for n, q in enumerate(keep):        # K given the rest is Gaussian
            _, best, F = self.solve(q)
            K[n] = rng.normal(best[0], np.sqrt(np.linalg.inv(F)[0, 0]))
        top = r.samples[np.argmax(r.logl)]
        return dict(names=np.array(['K'] + self.names), draws=np.column_stack([K, keep]), logz=r.logz[-1], logz_err=r.logzerr[-1], best=top, linear=self.solve(top)[1])


def main(job, result):
    '''Fit the velocities in the file `job` as an eccentric and as a circular orbit, and write both to `result`.'''
    with np.load(job) as z:
        given = {k: z[k] for k in z.files}
    nlive, seed = int(given.pop('nlive')), int(given.pop('seed'))
    given = {k: v if v.ndim else v.item() for k, v in given.items()}
    out = {}
    for name, eccentric in (('eccentric', True), ('circular', False)):
        for k, v in Orbit(eccentric=eccentric, **given).run(nlive, seed).items():
            out[f'{name} {k}'] = v
    np.savez(result, **out)


if __name__ == '__main__':
    sys.path.pop(0)                 # this folder: its files are not modules for anything that is imported here
    main(*sys.argv[1:3])
