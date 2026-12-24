"""
ADR 0077: sudden jumps in the JWST light curves that audit.py read.

    python -I jumps.py white                                   # criterion 2: white noise
    python -I jumps.py survey <audit folder> <out folder>      # criteria 1 and 4: a quick fit of every curve that holds a transit, and the jumps in what it leaves
    python -I jumps.py inject <out folder>                     # criterion 3: steps put into the curves in which none was found

The quick fit is a least-squares fit of a transit (Rp/R*, a/R*, b, mid-time, two limb darkening coefficients) and a quadratic baseline, from the archive's shape.
"""
import glob
import os
import sys
from pathlib import Path

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis import jumps  # noqa: E402


def model(q, x, P):
    k, a, b, late, u1, u2 = q
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = late, P, abs(k), a, np.degrees(np.arccos(min(abs(b) / a, 1.))), 0., 90., [u1, u2], 'quadratic'
    return batman.TransitModel(p, x).light_curve(p)


def quick(t, f, P, k, a, b, middle):
    '''(residuals, the parameters, the model) of the best fit from several starts, the baseline solved at each step.'''
    x = np.ascontiguousarray(t - middle)
    base = np.vander((t - t.mean()) / np.ptp(t), 3)

    def baseline(m):
        c, *_ = np.linalg.lstsq(base * m[:, None], f, rcond=None)
        return base @ c
    left = lambda q: f - (m := model(q, x, P)) * baseline(m)  # noqa: E731
    noise = np.std(np.diff(f)) / 2 ** 0.5
    best = None
    for start in (b, 0.2, 0.6):
        for scale in (1., 1.2):
            try:
                r = least_squares(lambda q: left(q) / noise, (k, a * scale, start, 0., 0.2, 0.1), bounds=((0, 1.5, 0, -0.1, -0.5, -0.5), (0.4, 400, 1.2, 0.1, 1.2, 1.2)), x_scale=(0.01, a / 10, 0.1, 1e-3, 0.1, 0.1), max_nfev=60)
            except ValueError:
                continue
            if best is None or r.cost < best.cost:
                best = r
    return left(best.x), best.x, model(best.x, x, P)


def clip(t, f):
    '''Without the points more than 5 from the median of the 11 around them: cosmic rays.'''
    d = f - pd.Series(f).rolling(11, center=True, min_periods=3).median().to_numpy()
    keep = np.abs(d) < 5 * 1.4826 * np.median(np.abs(d - np.median(d)))
    return t[keep], f[keep]


def survey(audit, out):
    from firefly.prior import archive
    from firefly.prior import ephemeris_source
    from firefly.analysis.ephemeris import transit_shape
    from firefly.analysis.preflight import contacts
    from firefly.curves import capped_window
    from firefly.utils.constants import AU, R_JUP, R_SUN
    os.makedirs(f'{out}/residuals', exist_ok=True)
    archive.catalog.load()
    table = pd.concat([pd.read_csv(p) for p in sorted(glob.glob(f'{audit}/audit_*.csv'))])
    table = table[(table.state == 'read') & (table.holds == 'transit')]
    rows = []
    for (obs, detectors), group in table.groupby(['obs_id', table.detectors.fillna('')]):
        row = group.sort_values('snr').iloc[-1]                                  # the planet that shows best
        try:
            path = [p for p in glob.glob(f'{audit}/curves/{obs}*/*.csv') if 'split' not in p]
            path = ([p for p in path if detectors and detectors in p] or path)[0]
            d = pd.read_csv(path).dropna(subset=['Time', 'Flux']).sort_values('Time')
            t, f = clip(d.Time.to_numpy(float), (d.Flux / d.Flux.median()).to_numpy(float))
            r = archive.catalog.nasa[archive.catalog.nasa.pl_name == row.planet].iloc[0]
            source, _, _ = ephemeris_source.candidates(row.planet, archive.catalog)
            a = r.pl_orbsmax * AU / (r.st_rad * R_SUN)
            long = float(contacts(transit_shape(source.P, r.pl_radj * R_JUP / (r.st_rad * R_SUN), a, r.pl_orbincl))) / 1440          # days
            reach = capped_window(12, source.P, 1440 * long) * long / 2                          # what Firefly keeps of a curve: no eclipse, no phase curve (ADR 0037)
            near = np.abs(t - source.nearest(np.median(t))[0]) < reach
            if near.sum() > 100:
                t, f = t[near], f[near]
            left, q, shape = quick(t, f, source.P, r.pl_radj * R_JUP / (r.st_rad * R_SUN), a, a * np.cos(np.radians(r.pl_orbincl)), source.nearest(np.median(t))[0])
        except Exception as e:
            rows.append(dict(obs=obs, detectors=detectors, planet=row.planet, problem=f'{type(e).__name__}: {e}'[:80]))
            continue
        found = jumps.find(t, left)
        middle = source.nearest(np.median(t))[0] + q[3]
        inside = np.abs(t - middle)[shape < 1 - 1e-6]
        half = float(inside.max()) if len(inside) else np.nan
        _, _, error = jumps.differences(t, left)
        name = f'{obs}{"_" + detectors if detectors else ""}'
        pd.DataFrame(dict(Time=t, Residual=left, Model=shape)).to_csv(f'{out}/residuals/{name}.csv', index=False)
        base = dict(obs=obs, detectors=detectors, planet=row.planet, instrument=row.instrument, points=len(t), noise=1e6 * np.std(np.diff(left)) / 2 ** .5, scatter=1e6 * np.std(left), error=1e6 * error, half=24 * half, jumps=len(found))
        rows += [dict(base, hours=24 * (j['time'] - middle), size=1e6 * j['size'], sigma=j['sigma']) for j in found] or [base]
        print(name, row.planet, len(found), flush=True)
        pd.DataFrame(rows).to_csv(f'{out}/survey.csv', index=False)
    d = pd.DataFrame(rows).drop_duplicates(['obs', 'detectors'])
    good = d[d.problem.isna()] if 'problem' in d else d
    print(f'{len(d)} curves, {len(good)} fitted, {int((good.jumps > 0).sum())} with a jump')
    print(good.assign(flagged=good.jumps > 0, instrument=good.instrument.str.split('/').str[0]).groupby('instrument').flagged.agg(['size', 'sum']))


def inject(out, seed=0):
    rng, rows = np.random.default_rng(seed), []
    d = pd.read_csv(f'{out}/survey.csv')
    for r in d[d.jumps == 0].itertuples():
        c = pd.read_csv(f'{out}/residuals/{r.obs}{"_" + r.detectors if isinstance(r.detectors, str) and r.detectors else ""}.csv')
        at, _, error = jumps.differences(c.Time, c.Residual)
        for want in (5., 7., 10.):
            for _ in range(4):
                k = rng.choice(at)
                step = np.where(np.arange(len(c)) >= k, want * error * rng.choice((-1, 1)), 0.)
                base = np.vander((c.Time - c.Time.mean()) / np.ptp(c.Time), 3)          # the baseline of a fit takes a part of it
                y = c.Residual + step
                y -= base @ np.linalg.lstsq(base, y, rcond=None)[0]
                found = jumps.find(c.Time, y)
                rows.append(dict(want=want, seen=any(abs(j['time'] - c.Time[k]) < 5 / 1440 for j in found), others=sum(abs(j['time'] - c.Time[k]) > 10 / 1440 for j in found)))
    print(pd.DataFrame(rows).groupby('want').agg(steps=('seen', 'size'), found=('seen', 'mean'), others=('others', 'mean')).round(3))


def white(seed=0):
    rng = np.random.default_rng(seed)
    flagged = sum(bool(jumps.find(np.arange(n) * 60 / 86400, rng.normal(0, 1e-4, n))) for n in rng.integers(200, 2000, 2000))
    print(f'white noise: {flagged} of 2000 curves have a jump')


if __name__ == '__main__':
    {'white': white, 'survey': survey, 'inject': inject}[sys.argv[1]](*(os.path.expanduser(a) for a in sys.argv[2:]))
