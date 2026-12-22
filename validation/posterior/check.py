"""
ADR 0065, criteria 1 and 4: python -I check.py <code folder> <folder with old runs>. Needs a python with TransitFit.
1: dynesty (nlive 500, 10 seeds) on a Gaussian and on a flat valley whose exact quantiles are known, with and without the weights.
4: every results pickle found below the folder: how far TransitFit's Best and its unweighted median are from the weighted median, and the interval against TransitFit's own asymmetric errors.
"""
import os
import sys

import numpy as np


def nested(loglike, transform, seed):
    import dynesty
    s = dynesty.NestedSampler(loglike, transform, 2, nlive=500, rstate=np.random.default_rng(seed))
    s.run_nested(print_progress=False)
    r = s.results
    return r.samples, np.exp(r.logwt - r.logwt.max()), r.logl


def exact(density, x):
    p = np.array([density(v) for v in x])
    return np.interp((0.16, 0.5, 0.84), np.cumsum(p) / p.sum(), x)


def criterion_1(quantiles):
    from scipy.stats import norm
    # a/R* 1.3 to 7.3 and i 60 to 90 as in a shallow planet: the data hold the duration, here sqrt(1 - b^2)/a, and a has a Gaussian prior of 20% round 4.48
    duration, err = np.sqrt(1 - 0.18 ** 2) / 4.48, 0.012

    def like(x):
        b2 = (x[0] * np.cos(np.radians(x[1]))) ** 2
        return -0.5 * ((np.sqrt(max(1 - b2, 0)) / x[0] - duration) / err) ** 2 if b2 < 1 else -1e7
    grid_a, grid_i = np.linspace(1.3, 9, 1200), np.linspace(60, 90, 1200)
    A, I = np.meshgrid(grid_a, grid_i, indexing='ij')
    b2 = (A * np.cos(np.radians(I))) ** 2
    p = np.where(b2 < 1, np.exp(-0.5 * ((np.sqrt(np.clip(1 - b2, 0, None)) / A - duration) / err) ** 2), 0) * np.exp(-0.5 * ((A - 4.48) / 0.896) ** 2)
    truth = {'gaussian': norm.ppf((0.16, 0.5, 0.84), 4.3, 0.5), 'valley': np.interp((0.16, 0.5, 0.84), np.cumsum(p.sum(1)) / p.sum(), grid_a)}
    cases = {'gaussian': (lambda x: -0.5 * (((x[0] - 4.3) / 0.5) ** 2 + (x[1] / 0.3) ** 2), lambda u: np.array([10 * u[0], 6 * u[1] - 3])),
             'valley': (like, lambda u: np.array([norm.ppf(u[0], 4.48, 0.896), 60 + 30 * u[1]]))}
    for name, (loglike, transform) in cases.items():
        t = truth[name]
        sd = (t[2] - t[0]) / 2
        off, bare, best = [], [], []
        for seed in range(10):
            x, w, logl = nested(loglike, transform, seed)
            off.append((quantiles(x[:, 0], w) - t) / sd)
            bare.append((quantiles(x[:, 0], np.ones(len(x))) - t) / sd)
            best.append(x[np.argmax(logl), 0])
        print(f'{name}: exact {np.round(t, 3)}; largest distance in posterior errors, weighted {np.abs(off).max(0).round(3)}, without weights {np.abs(bare).max(0).round(2)}; '
              f'Best of the 10 seeds {min(best):.2f} to {max(best):.2f}, median {t[1] + sd * np.min(off, 0)[1]:.2f} to {t[1] + sd * np.max(off, 0)[1]:.2f}', flush=True)


def criterion_4(posterior, base):
    from transitfit.new_error_analysis import get_quantiles_on_best_val
    files = sorted(os.path.join(r, f) for r, _, fs in os.walk(base) for f in fs if f.endswith('results.pkl'))
    rows, bad, worst, early = {}, [], 0., 0
    for path in files:
        try:
            names, x, w, best = posterior.read_batch(path)
            found = posterior.summarise_batch(names, x, w, best)
            if 1 / np.sum(w ** 2) < posterior.ENOUGH:
                early += 1
                continue
        except Exception as e:
            bad.append((path.replace(base, ''), repr(e)[:80]))
            continue
        for i, (p, f) in enumerate(names):
            if p not in posterior.NAMES:
                continue
            r = found[posterior.NAMES[p], f if p.startswith('rp') else None]
            sd = (r['lower'] + r['upper']) / 2
            rows.setdefault(posterior.NAMES[p], []).append(((r['best'] - r['median']) / sd, (np.median(x[:, i]) - r['median']) / sd))
            low, high = get_quantiles_on_best_val(x[:, i], w, best[i])                  # TransitFit's: 68.27% of what lies on each side of Best
            at = w[x[:, i] < best[i]].sum()
            mine = posterior.quantiles(x[:, i], w, ((1 - .6827) * at, at + .6827 * (1 - at))) - best[i]
            worst = max(worst, abs(abs(mine[0]) - abs(low)) / sd, abs(abs(mine[1]) - abs(high)) / sd)
    print(f'{len(files)} pickles, {len(bad)} not read, {early} stopped too early to say anything', *bad, sep='\n  ')
    for name, values in rows.items():
        v = np.abs(np.array(values))
        print(f'{name}: {len(v)} fits; |Best - median| in posterior errors: median {np.median(v[:, 0]):.2f}, over 1 in {np.mean(v[:, 0] > 1):.0%}, largest {v[:, 0].max():.1f}; '
              f'TransitFit\'s own median: {np.median(v[:, 1]):.2f}, largest {v[:, 1].max():.1f}')
    print(f'the ends of TransitFit\'s asymmetric errors, from the same samples with these quantiles: at most {worst:.3f} posterior errors apart')


if __name__ == '__main__':
    sys.path.insert(0, os.path.abspath(sys.argv[1]))
    import firefly
    from firefly.analysis import posterior
    print(firefly.__file__)
    criterion_1(posterior.quantiles)
    criterion_4(posterior, os.path.expanduser(sys.argv[2]))
