"""
How steep are real light curves (ADR 0062)? The linear and the quadratic detrending coefficient of every curve on disk, per mission.

    python -I slopes.py jwst  <audit folder> [<audit folder>] <archive tables> <out.csv>     # the white-light curves validation/jwst/audit.py downloaded
    python -I slopes.py plato <store of validation/plato> <out.csv>
    python -I slopes.py zips  <out.csv> <run zip> [<run zip> ...]                            # the split curves of finished runs, with the shape they fitted
    python -I slopes.py report <csv> [<csv> ...]
    python -I slopes.py cut <csv> [<csv> ...]                                               # what the package's limits cut (criterion 3)

Nothing is sampled. Each curve is cut as a run cuts it (`capped_window`), divided by its median and fitted by linear least squares with TransitFit's own detrending model,

    flux = level + depth (shape - 1) + d0 (t - t01) + d1 (t - t01)^2,

t01 the mid-time (moved to where chi-squared is least within 20 minutes when the transit is clear), points beyond 5 sigma left out once, the errors enlarged by the square root of the reduced chi-squared.
"""
import glob
import io
import os
import re
import sys
import zipfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import batman  # noqa: E402
from firefly.analysis.ephemeris import covers_the_transit, transit_shape  # noqa: E402
from firefly.analysis.preflight import contacts  # noqa: E402
from firefly.curves import capped_window  # noqa: E402
from firefly.missions import Mission, TessMission  # noqa: E402
from scipy.optimize import lsq_linear  # noqa: E402

LIMITS = (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0)
SHARES = (0.001, 0.002, 0.005, 0.01, 0.02, 0.05)


def coefficients(time, flux, error, P, t0, shape, mission=Mission):
    '''
    One curve (all of one visit or epoch): a dict with d0, d1 and their errors, the limit `mission` gives a curve of this length and flux, and the depth with d0 and d1 held
    within it; or None if it does not cover the transit. A TESS curve that was saved divided by its median has no limit (NaN): its flux is not in the file.
    '''
    good = np.isfinite(time) & np.isfinite(flux) & np.isfinite(error) & (error > 0)
    time, flux, error = time[good], flux[good], error[good]
    t14 = contacts(shape)
    if not len(time) or not np.isfinite(t14):
        return None
    centre = t0 + round((np.median(time) - t0) / P) * P
    near = np.abs(time - centre) <= 0.5 * t14 * capped_window(12, P, t14, 0.15) / 1440
    time, flux, error = time[near], flux[near], error[near]
    if not covers_the_transit(time, centre, t14)[0]:
        return None
    level = np.median(flux)
    flux, error = flux / level, error / level

    def fit(dt, keep):
        shape.t0 = centre + dt
        dip = batman.TransitModel(shape, time).light_curve(shape) - 1
        t = time - centre - dt
        A = np.column_stack([np.ones_like(t), dip, t, t ** 2])
        W = A[keep] / error[keep, None]
        x, *_ = np.linalg.lstsq(W, flux[keep] / error[keep], rcond=None)
        r = (flux - A @ x) / error
        return (r[keep] ** 2).sum(), x, r, np.linalg.pinv(W.T @ W)
    keep = np.ones(len(time), bool)
    chi2, x, r, cov = fit(0., keep)
    keep = np.abs(r) < 5 * max(1.4826 * np.median(np.abs(r)), 1e-12)
    chi2, x, r, cov = fit(0., keep)
    dt, scale = 0., max(1., chi2 / max(keep.sum() - 4, 1))
    if x[1] / np.sqrt(cov[1, 1] * scale) > 20:
        steps = np.arange(-20, 20.5, 1) / 1440
        dt = steps[int(np.argmin([fit(s, keep)[0] for s in steps]))]
        chi2, x, r, cov = fit(dt, keep)
        scale = max(1., chi2 / max(keep.sum() - 4, 1))
    e = np.sqrt(np.diag(cov) * scale)
    reach = float(np.abs(time - centre).max())
    limit = np.nan if mission is TessMission and level < 10 else mission.trend_limit(reach, level, 2)
    held = x[1]
    if np.isfinite(limit) and max(abs(x[2]), abs(x[3])) > limit:
        t = time - centre - dt
        shape.t0 = centre + dt
        A = np.column_stack([np.ones_like(t), batman.TransitModel(shape, time).light_curve(shape) - 1, t, t ** 2])[keep] / error[keep, None]
        held = lsq_linear(A, flux[keep] / error[keep], bounds=([-np.inf, -np.inf, -limit, -limit], [np.inf, np.inf, limit, limit])).x[1]
    return dict(level=level, points=int(keep.sum()), half_window=reach, limit=limit, held=held, norm=1 / x[0], depth=x[1], snr=x[1] / e[1], d0=x[2], e0=e[2], d1=x[3], e1=e[3], shift=dt * 1440)


def split(time, P, t0):
    '''The epoch number of every time.'''
    return np.round((time - t0) / P).astype(int)


def jwst(*args):
    *audits, tables, out = args
    from firefly.prior import archive
    from firefly.prior import ephemeris_source
    from firefly.utils.constants import AU, R_JUP, R_SUN
    work = os.path.join(os.path.dirname(out), 'work')
    os.makedirs(os.path.join(work, 'firefly'), exist_ok=True)
    if not os.path.exists(os.path.join(work, 'firefly', 'data')):
        os.symlink(tables, os.path.join(work, 'firefly', 'data'))
    os.chdir(work)
    archive.catalog.load()
    rows, seen = [], set()
    for folder in audits:
        table = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(folder, 'audit_*.csv'))])
        for r in table[(table.state == 'read') & (table.holds == 'transit')].itertuples():
            path = os.path.join(folder, 'curves', r.obs_id, f'{r.obs_id}.csv')
            if (r.obs_id, r.planet) in seen or not os.path.exists(path):
                continue
            seen.add((r.obs_id, r.planet))
            p = archive.catalog.nasa[archive.catalog.nasa.pl_name == r.planet].iloc[0]
            eph, _, _ = ephemeris_source.candidates(r.planet, archive.catalog)
            d = pd.read_csv(path)
            t = d.Time.to_numpy()
            shape = transit_shape(eph.P, p.pl_radj * R_JUP / (p.st_rad * R_SUN), p.pl_orbsmax * AU / (p.st_rad * R_SUN), p.pl_orbincl)
            c = coefficients(t, d['Flux'].to_numpy(), d['Flux err'].to_numpy(), eph.P, eph.nearest(np.median(t))[0], shape)
            if c:
                rows.append(dict(mission='JWST', mode=f'{r.instrument.split("/")[0]} {r.filters}', planet=r.planet, curve=r.obs_id, **c))
    pd.DataFrame(rows).to_csv(out, index=False)


def plato(store, out):
    import json
    rows = []
    for i in range(8):
        truth = json.load(open(os.path.join(store, f'{i}.json')))
        d = pd.read_csv(os.path.join(store, f'{i}.csv'))
        t = d.Time.to_numpy()
        n = split(t, truth['P'], truth['t0'])
        for epoch in np.unique(n):
            m = n == epoch
            c = coefficients(t[m], d['Flux'].to_numpy()[m], d['Flux err'].to_numpy()[m], truth['P'], truth['t0'], transit_shape(truth['P'], truth['k'], truth['a'], truth['inc']))
            if c:
                rows.append(dict(mission='PLATO', mode='simulated', planet=i, curve=f'{i} epoch {epoch}', **c))
    pd.DataFrame(rows).to_csv(out, index=False)


def zips(out, *paths):
    rows = []
    for path in paths:
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            planet = names[0].split('/')[0]
            read = lambda end: pd.read_csv(io.BytesIO(z.read([n for n in names if n.endswith(end)][0])))
            fit = read('output_parameters/summary_output.csv')
            value = lambda name, filt=None: float(fit[(fit.Parameter == name) & ((fit.Filter.astype(str) == str(filt)) if filt is not None else True)].Best.iloc[0])
            labels = dict(zip(*read('filter_labels.csv').iloc[:, :2].to_numpy().T)) if any(n.endswith('filter_labels.csv') for n in names) else {}
            data = read('data_paths.csv')
            for r in data.itertuples():
                name = planet + '/' + r.Path.split(f'/{planet}/', 1)[-1]
                if name not in names:
                    continue
                d = pd.read_csv(io.BytesIO(z.read(name))).to_numpy(float)
                c = coefficients(d[:, 0], d[:, 1], d[:, 2], value('P'), value('t0'), transit_shape(value('P'), value('rp/r*', r.Filter), value('a/r*'), value('inc')), TessMission if str(labels.get(r.Filter, 'TESS')).startswith('TESS') else Mission)
                label = str(labels.get(r.Filter, 'TESS'))
                if c:
                    rows.append(dict(mission=label.split()[0], mode=label, planet=planet, curve=name, **c))
    pd.DataFrame(rows).to_csv(out, index=False)


def read(paths):
    d = pd.concat([pd.read_csv(p) for p in paths])
    programme = d.curve.str.extract(r'^jw(\d{5})')[0].astype(float)
    d['mission'] = np.where(programme.isna(), d.mission, np.where(programme % 2 == 1, 'JWST, odd programmes', 'JWST, even programmes'))
    return d


def cut(*paths):
    d = read(paths)
    print('curves with a limit; of them with a coefficient beyond it by 3 errors; with the transit measured (S/N over 7.1); of those with the depth moved by over 1 error when the coefficients are held within the limit\n')
    d['beyond'] = np.maximum(d.d0.abs() - 3 * d.e0, d.d1.abs() - 3 * d.e1) > d.limit
    d['moved'] = (d.held - d.depth).abs() / (d.depth / d.snr).abs()
    for name, g in d[d.limit.notna()].groupby('mission'):
        clear = g[g.snr > 7.1]
        print(f'{name:24s} {len(g):5d} curves, limit {g.limit.min():.3g} to {g.limit.max():.3g}: {int(g.beyond.sum())} beyond ({g.beyond.mean():.1%}); {len(clear)} measured, {int((clear.moved > 1).sum())} moved ({(clear.moved > 1).mean():.1%})')
    print(f'{int(d.limit.isna().sum())} TESS curves were saved without their flux and have no limit to check\n')
    for r in d[d.beyond | ((d.moved > 1) & (d.snr > 7.1))].itertuples():
        print(f'{r.mode} {r.planet} {r.curve.split("/")[-1]}: d0 {r.d0:.3g} +- {r.e0:.2g}, d1 {r.d1:.3g} +- {r.e1:.2g}, limit {r.limit:.3g}; depth over the expected {r.depth:.3g} (S/N {r.snr:.0f}), held {r.held:.3g} ({r.moved:.1f} errors)')


def report(*paths):
    d = read(paths)
    for by in (['mission'], ['mission', 'mode'], ['mission', 'planet']):
        for key, g in d.groupby(by):
            if by[-1] != 'mission' and (by[-1] == 'planet') != (key[0] == 'TESS'):
                continue
            a0, a1 = g.d0.abs(), g.d1.abs()
            sig0, sig1 = (a0 > 3 * g.e0), (a1 > 3 * g.e1)
            print(f"{' '.join(map(str, key))[:60]:60s} {len(g):4d} curves, half window {g.half_window.median():.3f} d")
            print('    |d0| per day   median {:.2g}, 90% {:.2g}, largest {:.2g}; its error, median {:.2g}'.format(a0.median(), a0.quantile(.9), a0.max(), g.e0.median()))
            print('    |d1| per day^2 median {:.2g}, 90% {:.2g}, largest {:.2g}; its error, median {:.2g}'.format(a1.median(), a1.quantile(.9), a1.max(), g.e1.median()))
            print('    beyond a limit by 3 errors (d0 / d1): ' + ', '.join(f'{L:g}: {int(((a0 - 3 * g.e0) > L).sum())}/{int(((a1 - 3 * g.e1) > L).sum())}' for L in LIMITS))
            x = np.maximum(a0 - 3 * g.e0, a1 - 3 * g.e1) / np.maximum(1 / g.half_window, 1 / g.half_window ** 2)
            print('    beyond X x max(1/h, 1/h^2), h the half window, by 3 errors: ' + ', '.join(f'X {X:g}: {int((x > X).sum())}' for X in SHARES))
            print('    norm {:.4f} to {:.4f}; |norm - 1| over 0.05: {}'.format(g.norm.min(), g.norm.max(), int(((g.norm - 1).abs() > 0.05).sum())) + (f'; 1000 e-/s over the level: {1000 / g.level.median():.3g}' if g.level.median() > 10 else ''))


if __name__ == '__main__':
    what, *rest = sys.argv[1:]
    {'jwst': jwst, 'plato': plato, 'zips': zips, 'report': report, 'cut': cut}[what](*[os.path.abspath(os.path.expanduser(r)) for r in rest])
