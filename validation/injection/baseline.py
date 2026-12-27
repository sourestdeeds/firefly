"""
ADR 0085: the folded curves of saved fits of the injections (ADR 0050), fitted again with the baseline fixed, as TransitFit's last stage does, and with a level, a slope and a quadratic term integrated out.
    python -I baseline.py run <arm folder> <out.csv> [<processes>]
    python -I baseline.py read <out.csv>
"""
import csv, glob, io, json, os, re, sys, zipfile
from multiprocessing import Pool

import batman
import numpy as np
import pandas as pd

FREE = 0.01                 # the standard deviation of each baseline term, a hundredth of the flux: far more than is left of one


def load(folder):
    truth = json.load(open(folder + '/truth.json'))
    with zipfile.ZipFile(glob.glob(glob.escape(folder) + '/firefly/folded/*.zip')[0]) as z:
        read = lambda end: z.read(next(n for n in z.namelist() if n.endswith(end))).decode()
        curve = pd.read_csv(io.StringIO(read('quick_plot-folded_curve_filter_0.csv'))).dropna()
        last = read('transitfit_priors.txt').split('Priors:')[-1]                     # those of the folded stage
        post = {r['Parameter']: tuple(float(r[c]) for c in ('Median', 'Lower_error', 'Upper_error')) for r in csv.DictReader(io.StringIO(read('output_parameters/posterior.csv')))}
        verdict = json.loads(read('verdict.json'))['grade']
        name = next(n for n in z.namelist() if n.endswith('samples/final_batch_0.csv.gz'))
        s = pd.read_csv(io.BytesIO(z.read(name)), compression='gzip')
    number = lambda key, what: float(re.search(rf'^{key}:.*?{what}: ([-\d.e+]+)', last, re.M)[1])
    w = s.weight / s.weight.sum()
    q = [(float((s[c] * w).sum()), float(np.sqrt(((s[c] - (s[c] * w).sum()) ** 2 * w).sum()))) for c in ('q0_f0', 'q1_f0')]
    return truth, curve, dict(P=number('P', 'value'), t0=number('t0', 'value'), a=(number('a', 'mean'), number('a', 'stdev')), inc=(number('inc', 'mean'), number('inc', 'stdev')),
                              rp=(number('rp', 'min'), number('rp', 'max')), q=q), post, verdict


def fit(curve, p, free, seed):
    '''Medians and errors, {name: (median, lower, upper)}, of Rp/R*, a/R* and b.'''
    import dynesty
    from scipy.stats import norm
    t, f, e = (curve[c].to_numpy(float) for c in ('Time', 'Flux', 'Flux_err'))
    x = (t - p['t0'] + p['P'] / 2) % p['P'] - p['P'] / 2
    weight = 1 / e ** 2
    B = np.vander(x / np.abs(x).max(), 3)
    inverse = np.linalg.inv(B.T @ (B * weight[:, None]) + np.eye(3) / FREE ** 2)
    m = batman.TransitParams()
    m.t0, m.per, m.ecc, m.w, m.limb_dark, m.rp, m.a, m.inc, m.u = 0., p['P'], 0., 90., 'quadratic', .1, 10., 89., [.3, .2]
    model = batman.TransitModel(m, x)

    def prior(u):
        return np.array([p['rp'][0] + u[0] * (p['rp'][1] - p['rp'][0]), norm.ppf(u[1], *p['a']), norm.ppf(u[2], *p['inc']), norm.ppf(u[3], *p['q'][0]), norm.ppf(u[4], *p['q'][1])])

    def loglike(v):
        if v[1] <= 1.05 + v[0] or not (0 < v[3] < 1 and 0 < v[4] < 1):
            return -1e10
        m.rp, m.a, m.inc = v[0], v[1], v[2] if v[2] <= 90 else 180 - v[2]
        m.u = [2 * v[3] ** .5 * v[4], v[3] ** .5 * (1 - 2 * v[4])]
        flux = model.light_curve(m)
        if np.isclose(flux, 1, atol=0., rtol=1e-7).all():
            return -.5e7                                                            # TransitFit's own penalty
        r = f - flux
        chi2 = (r * r * weight).sum()
        if free:
            d = B.T @ (r * weight)
            chi2 -= d @ inverse @ d
        return -.5 * chi2
    s = dynesty.NestedSampler(loglike, prior, 5, nlive=400, sample='rwalk', rstate=np.random.default_rng(seed))
    s.run_nested(dlogz=.1, print_progress=False)
    r = s.results
    w = np.exp(r.logwt - r.logz[-1])
    out = {}
    for name, v in (('k', r.samples[:, 0]), ('a', r.samples[:, 1]), ('b', np.abs(r.samples[:, 1] * np.cos(np.radians(r.samples[:, 2]))))):
        o = np.argsort(v)
        c = np.cumsum(w[o]) / w.sum()
        lo, mid, up = np.interp([.1587, .5, .8413], c, v[o])
        out[name] = mid, mid - lo, up - mid
    return out


def one(folder):
    try:
        truth, curve, p, post, grade = load(folder)
        row = dict(number=truth['number'], star=truth['star'], grade=grade, points=len(curve), **{f'true_{x}': truth[x] for x in 'kab'})
        for x, name in (('k', 'rp/r*'), ('a', 'a/r*'), ('b', 'b')):
            row.update({f'{x}_run': post[name][0], f'{x}_run_lo': post[name][1], f'{x}_run_up': post[name][2]})
        for way, free in (('fixed', False), ('free', True)):
            for x, (mid, lo, up) in fit(curve, p, free, 85 + truth['number']).items():
                row.update({f'{x}_{way}': mid, f'{x}_{way}_lo': lo, f'{x}_{way}_up': up})
        return row
    except Exception as e:
        return dict(number=int(os.path.basename(folder)), error=f'{type(e).__name__}: {e}')


def read(path):
    d = pd.read_csv(path)
    if 'error' in d and d.error.notna().any():
        print('NOT FITTED:', d[d.error.notna()][['number', 'error']].to_string(index=False))
        d = d[d.error.isna()]
    d = d[d.grade != 'no valid solution']
    size = lambda x, way: (d[f'{x}_{way}_lo'] + d[f'{x}_{way}_up']) / 2
    z = lambda x, way: ((d[f'{x}_{way}'] - d[f'true_{x}']) / np.where(d[f'true_{x}'] > d[f'{x}_{way}'], d[f'{x}_{way}_up'], d[f'{x}_{way}_lo'])).abs()
    ratio, off = size('k', 'fixed') / size('k', 'run'), (d.k_fixed - d.k_run).abs() / size('k', 'run')
    print(f'{len(d)} fits. 1. the stand-in, baseline fixed, against the run: error of Rp/R* {ratio.median():.3f} times (16 to 84%: {ratio.quantile(.16):.2f} to {ratio.quantile(.84):.2f}); median within 0.25 errors for {(off < .25).mean():.1%}')
    for x, name in (('k', 'Rp/R*'), ('a', 'a/R*'), ('b', 'b')):
        print(f'{name:6} within 1 error: run {(z(x, "run") < 1).mean():.1%}, fixed {(z(x, "fixed") < 1).mean():.1%}, free {(z(x, "free") < 1).mean():.1%}; within 2: {(z(x, "run") < 2).mean():.1%}, {(z(x, "fixed") < 2).mean():.1%}, {(z(x, "free") < 2).mean():.1%}; '
              f'errors free / fixed {(size(x, "free") / size(x, "fixed")).median():.3f}; into the error {int(((z(x, "fixed") >= 1) & (z(x, "free") < 1)).sum())}, out {int(((z(x, "fixed") < 1) & (z(x, "free") >= 1)).sum())}')
    t = pd.DataFrame({'star': d.star, 'run': z('k', 'run') < 1, 'fixed': z('k', 'fixed') < 1, 'free': z('k', 'free') < 1, 'errors': size('k', 'free') / size('k', 'fixed')})
    print(t.groupby('star').agg(n=('run', 'size'), run=('run', 'mean'), fixed=('fixed', 'mean'), free=('free', 'mean'), errors=('errors', 'median')).round(2).to_string())


if __name__ == '__main__':
    if sys.argv[1] == 'read':
        read(sys.argv[2])
    else:
        folders = sorted(glob.glob(os.path.join(os.path.expanduser(sys.argv[2]), '[0-9]*')))
        with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 8) as pool:
            rows = []
            for r in pool.imap_unordered(one, folders):
                rows.append(r)
                pd.DataFrame(rows).sort_values('number').to_csv(sys.argv[3], index=False)
        read(sys.argv[3])
