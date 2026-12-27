"""
Looked at after ADR 0085, an exploration and no test: the depth that a least-squares fit finds where there is no transit, in the windows of the injections of ADR 0050 before anything is put in.
If the noise were white with the stated errors, those depths would scatter by their errors; the ratio is by how much the errors of a depth are too small for that star.
    python -I quiet_depths.py <arm folder> <store>
"""
import glob, json, os, sys
import batman
import numpy as np
import pandas as pd

rows = []
for f in sorted(glob.glob(os.path.join(os.path.expanduser(sys.argv[1]), '[0-9]*', 'truth.json'))):
    t = json.load(open(f))
    store = os.path.join(os.path.expanduser(sys.argv[2]), t['star'])
    c = pd.read_csv(os.path.join(store, t['sector'])).dropna()
    x, y, e = (c.iloc[:, i].to_numpy(float) for i in range(3))
    P, u = t['P'], json.load(open(os.path.join(store, 'star.json')))['u']
    T = P / np.pi * np.arcsin(min(1, np.sqrt((1 + t['k']) ** 2 - t['b'] ** 2) / t['a']))
    half = min(6 * T, max(.15 * P, 1.5 * T))
    n = np.round((x - t['t0']) / P)
    d = x - t['t0'] - n * P
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., P, t['k'], t['a'], t['inc'], 0., 90., u, 'quadratic'
    got = []
    for m in np.unique(n):
        w = (n == m) & (np.abs(d) < half)
        inside = w & (np.abs(d) < T / 2)
        if inside.sum() < .8 * T * 720 or (w & (d < -T / 2)).sum() < 20 or (w & (d > T / 2)).sum() < 20:
            continue
        shape = batman.TransitModel(p, d[w]).light_curve(p) - 1
        A = np.column_stack([shape / t['k'] ** 2 / 1., np.vander(d[w] / half, 3)])
        level = np.median(y[w])
        W = level / e[w]
        C = np.linalg.inv((A * W[:, None]).T @ (A * W[:, None]))
        q = C @ ((A * W[:, None]).T @ (y[w] / level * W))
        r = (y[w] / level - A @ q) * W
        got.append((q[0], np.sqrt(C[0, 0]), (r @ r) / (len(r) - 4)))
    if len(got) > 2:
        g = np.array(got)
        z = g[:, 0] / g[:, 1]
        mean = np.sum(g[:, 0] / g[:, 1] ** 2) / np.sum(1 / g[:, 1] ** 2) * np.sqrt(np.sum(1 / g[:, 1] ** 2))
        rows.append(dict(star=t['star'], sector=t['sector'], number=t['number'], epochs=len(g), spread=np.sqrt(np.mean(z ** 2)), white=np.sqrt(np.median(g[:, 2])), together=mean))
d = pd.DataFrame(rows)
t = d.groupby('star').agg(injections=('spread', 'size'), sectors=('sector', 'nunique'), epochs=('epochs', 'median'), spread=('spread', lambda v: np.sqrt(np.mean(v ** 2))), white=('white', 'median'), together=('together', lambda v: np.sqrt(np.mean(v ** 2))))
t['slow'] = t.spread / t.white
print('spread: scatter of single depths over their stated errors; white: what the scatter of the points alone explains; slow: what is left, noise on the length of a transit; together: the same for all epochs of a sector as one depth')
print(t.round(2).to_string())
print('all', d[['spread', 'white', 'together']].pow(2).mean().pow(.5).round(2).to_dict())
