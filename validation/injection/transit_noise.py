"""
ADR 0086: the error of Rp/R* made larger by the noise on the length of a transit, measured where there is none (the mirror of the phases the planets were put into), for the injections of ADR 0050.
    python -I transit_noise.py <arm folder> <store>
"""
import csv, glob, io, json, os, sys, zipfile
from pathlib import Path

import batman
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reported import medians  # noqa: E402

MEDIAN_CHI2 = 0.4549         # the median of z^2 of a Gaussian of unit width


def factor(folder, store, k, a, b):
    '''(f, false transits, the z of each) of the injection in `folder`, for a transit of the fitted shape k, a, b.'''
    t = json.load(open(folder + '/truth.json'))
    star = os.path.join(store, t['star'])
    P, u = t['P'], json.load(open(os.path.join(star, 'star.json')))['u']
    shift = t.get('shift', 0.3)                 # where the planet was put in; the noise is measured at its mirror
    real = t['t0'] - shift * P
    at = real + (1 - shift) * P
    inc = np.degrees(np.arccos(min(b / a, 1.)))
    T = P / np.pi * np.arcsin(min(1., np.sqrt(max((1 + k) ** 2 - b ** 2, 1e-6)) / a))
    half = min(6 * T, max(.15 * P, 1.5 * T))
    assert half <= 0.151 * P or half <= 1.51 * T, (t['star'], half / P)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, k, a, inc, 0., 90., u, 'quadratic'
    z = []
    for path in sorted(glob.glob(os.path.join(glob.escape(star), '*.csv'))):
        c = pd.read_csv(path).dropna()
        x, y, e = (c.iloc[:, i].to_numpy(float) for i in range(3))
        d = (x - at + P / 2) % P - P / 2
        epoch = np.round((x - at) / P)
        near = (np.abs(d) < half) & (np.abs(d) < 0.15 * P)          # never past phase 0.55 to 0.85
        for n in np.unique(epoch[near]):
            w = near & (epoch == n)
            inside = w & (np.abs(d) < T / 2)
            if inside.sum() < .8 * T * 720 or (w & (d < -T / 2)).sum() < 20 or (w & (d > T / 2)).sum() < 20:
                continue
            shape = batman.TransitModel(p, d[w]).light_curve(p) - 1
            A = np.column_stack([shape, np.vander(d[w] / half, 3)])
            level = np.median(y[w])
            W = level / e[w]
            C = np.linalg.inv((A * W[:, None]).T @ (A * W[:, None]))
            q = C @ ((A * W[:, None]).T @ (y[w] / level * W))
            z.append(q[0] / np.sqrt(C[0, 0]))
    z = np.array(z)
    f = max(1., float(np.sqrt(np.median(z ** 2) / MEDIAN_CHI2))) if len(z) >= 5 else 1.
    return f, len(z), z


if __name__ == '__main__':
    arm, store = (os.path.expanduser(v) for v in sys.argv[1:3])
    d = medians(arm)
    d = d[d.grade != 'no valid solution'].copy()
    got = [factor(os.path.join(arm, f'{r.number:04d}'), store, r.k, r.a, r.b) for r in d.itertuples()]
    d['f'], d['n'] = [g[0] for g in got], [g[1] for g in got]
    constant = float(d.f.median())
    z = d.z_k.abs()
    shares = lambda by: ((z / by) < 1).groupby(d.star).mean()
    print(f'{os.path.basename(arm.rstrip("/"))}: {len(d)} fits; median factor {constant:.2f} (16 to 84%: {d.f.quantile(.16):.2f} to {d.f.quantile(.84):.2f}); false transits per fit: median {d.n.median():.0f}, fewest {d.n.min()}')
    for name, by in (('as reported', 1), ('measured factor', d.f), ('constant factor', constant)):
        s = shares(by)
        print(f'  {name:16} Rp/R* within 1: {((z / by) < 1).mean():.1%}, within 2: {((z / by) < 2).mean():.1%}; sum over the stars of the distance from 68%: {(s - .6827).abs().sum():.3f}')
    for p, label in (('a', 'a/R*'), ('b', 'b')):
        v = d[f'z_{p}'].abs()
        print(f'  {label} with the factor: within 1: {((v / d.f) < 1).mean():.1%} (reported {(v < 1).mean():.1%}), within 2: {((v / d.f) < 2).mean():.1%} ({(v < 2).mean():.1%})')
    print(pd.DataFrame({'star': d.star, 'n': d.n, 'f': d.f, 'reported': z < 1, 'measured': (z / d.f) < 1, 'constant': (z / constant) < 1}).groupby('star').agg(fits=('f', 'size'), false_transits=('n', 'median'), factor=('f', 'median'), reported=('reported', 'mean'), measured=('measured', 'mean'), constant=('constant', 'mean')).round(2).to_string())
