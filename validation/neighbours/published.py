"""
ADR 0072, part A: does the offset of Han et al. 2025 (their Table 3, Zenodo 10.5281/zenodo.15693253, CC-BY-4.0) grow with the light of the neighbours?

    python -I published.py table3.csv crowding.csv

fp = (p_TGLC - p_lit) / p_TGLC of each planet against x = (1 - C) / C, C the median CROWDSAP of its two-minute SPOC files.
"""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize

DRAWS, CLEAN = 2000, 0.98


def line(x, y, e):
    '''(a, s) of y = a + s x by maximum likelihood, with an extra scatter.'''
    def cost(q):
        v = e**2 + np.exp(2 * q[2])
        return 0.5 * np.sum((y - q[0] - q[1] * x)**2 / v + np.log(v))
    return minimize(cost, (np.median(y), 0., np.log(0.03)), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-6)).x[:2]


def report(name, t, rng):
    '''The numbers of the criteria for the planets of `t`.'''
    x, y, e = ((1 - t.C) / t.C).to_numpy(), t.fp.to_numpy(), t.e.to_numpy()
    picks = [rng.integers(0, len(t), len(t)) for _ in range(DRAWS)]
    a, s = line(x, y, e)
    draws = np.array([line(x[i], y[i], e[i]) for i in picks[:500]])
    print(f'{name}: {len(t)} planets, x {x.min():.3f} to {x.max():.2f}, median {np.median(x):.3f}')
    print(f'  fp = a + s x: a {100 * a:.1f} +- {100 * draws[:, 0].std():.1f}%, s {s:.2f} +- {draws[:, 1].std():.2f} ({s / draws[:, 1].std():.1f} errors)')
    for label, some in ((f'C above {CLEAN}', t[t.C > CLEAN]), (f'C from 0.9 to {CLEAN}', t[(t.C <= CLEAN) & (t.C > 0.9)]), ('C under 0.9', t[t.C <= 0.9])):
        if len(some) > 4:
            f = some.fp.to_numpy()
            err = np.std([np.median(f[rng.integers(0, len(f), len(f))]) for _ in range(DRAWS)])
            print(f'  {label}: {len(f)} planets, median fp {100 * np.median(f):.1f} +- {100 * err:.1f}%')


if __name__ == '__main__':
    table, crowding = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2])
    table = table.rename(columns={'f_p_value': 'fp', 'f_p_error': 'e'})
    C = crowding.dropna(subset=['crowdsap']).groupby('TIC').crowdsap.median().rename('C')
    t = table.merge(C, left_on='TIC', right_index=True)
    t = t[np.isfinite(t.fp) & np.isfinite(t.e) & (t.e > 0)]
    print(f'{len(table)} rows, {len(t)} with a CROWDSAP and an error')
    rng = np.random.default_rng(0)
    report('All (the criteria)', t, rng)
    # not part of the criteria: the pipelines apart
    spoc = t.Photometry1.astype(str).str.fullmatch('SPOC')
    report('Literature that used SPOC only', t[spoc & t.Photometry2.isna()], rng)
    report('Other pipelines', t[~spoc], rng)
