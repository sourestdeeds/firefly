"""HAT-P-2 b, ADR 0066 criterion 3: both orbits fitted by least squares to the detrended curves of both runs; the level and the quadratic of each curve either held as the run left them or fitted again."""
import glob, io, math, os, sys, zipfile
import batman, numpy as np, pandas as pd
from scipy.optimize import least_squares
B = os.path.expanduser('~/DEV/firefly-runs/stack_1222/')
def load(job):
    z = zipfile.ZipFile([x for x in glob.glob(B + job + '/firefly/folded/*.zip') if 'failed' not in x][0])
    t = pd.read_csv(io.BytesIO(z.read([n for n in z.namelist() if n.endswith('Complete_results.csv')][0])), dtype=str).drop_duplicates('Parameter').set_index('Parameter').Best
    P = float(t['P']); parts = []
    for n in sorted(x for x in z.namelist() if x.endswith('_detrended.csv') and 'fitted_lightcurves/t0' in x):
        d = pd.read_csv(io.BytesIO(z.read(n))); ph = d['Phase'].to_numpy(float); ph = ph - np.round(ph.mean())
        ph = np.where(ph > .5, ph - 1, ph); parts.append((ph * P, d['Normalised flux'].to_numpy(float), d['Flux uncertainty'].to_numpy(float)))
    return P, (float(t['u0']), float(t['u1'])), parts
def fit(P, u, parts, e, w, refit):
    x = np.concatenate([p[0] for p in parts]); y = np.concatenate([p[1] for p in parts]); s = np.concatenate([p[2] for p in parts])
    ends = np.cumsum([0] + [len(p[0]) for p in parts]); p = batman.TransitParams()
    p.t0, p.per, p.ecc, p.w, p.u, p.limb_dark = 0., P, e, w, list(u), 'quadratic'
    f = (1 - e * e) / (1 + e * math.sin(math.radians(w))); Q = []
    if refit:
        for i, j in zip(ends[:-1], ends[1:]): Q.append(np.linalg.qr(np.vander(x[i:j] / .5, 3) / s[i:j, None])[0])
    p.a, p.inc, p.rp = 9., 88., .07; m = batman.TransitModel(p, x)
    def r(q):
        p.a, p.rp = q[0], q[2]; m = batman.TransitModel(p, x - q[3] / 1440); p.inc = math.degrees(math.acos(min(abs(q[1]) / (q[0] * f), 1.)))
        out = (y - m.light_curve(p)) / s
        for (i, j), k in zip(zip(ends[:-1], ends[1:]), Q): out[i:j] -= k @ (k.T @ out[i:j])
        return out
    best = min((least_squares(r, [9.5, b, .0688, 0.], x_scale=[.1, .05, 1e-4, .1], diff_step=1e-4) for b in (.1, .4)), key=lambda z: z.cost)
    c = np.linalg.inv(best.jac.T @ best.jac); red = 2 * best.cost / len(x)
    return best.x, np.sqrt(np.diag(c)), 2 * best.cost, red
for job in ('HAT-P-2_rule', 'HAT-P-2_circle'):
    P, u, parts = load(job); print(job, len(parts), 'curves, u', np.round(u, 3))
    for refit in (False,):
        for name, e, w in (('held e', .5172, 188.01), ('circle', 0., 90.)):
            q, er, chi, red = fit(P, u, parts, e, w, refit)
            print(f"  {'baselines refitted' if refit else 'as the run left them'} | {name}: a {q[0]:.3f} +- {er[0]:.3f}, b {abs(q[1]):.3f} +- {er[1]:.3f}, k {q[2]:.5f} +- {er[2]:.5f}, mid-time {q[3] * 60:+.1f} +- {er[3] * 60:.1f} s, chi2 {chi:.1f} ({red:.2f} per point)", flush=True)
