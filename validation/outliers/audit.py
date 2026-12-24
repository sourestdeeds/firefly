"""
ADR 0080: the rule of firefly/analysis/outliers.py on real curves that hold a transit.

    python -I audit.py jwst <folder with firefly/data> <out.csv> <audit folder>...      # the curves of ADR 0061's audits
    python -I audit.py tess <folder with firefly/data> <out.csv> <run folder>           # the curves of our saved TESS fits, the largest set of each planet

One row for each observation and planet; WASP-39 b is left out, since the rule was made with it in view.
"""
import glob
import os
import re
import sys
import zipfile
import zlib
from pathlib import Path

import batman
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.ephemeris import transit_shape  # noqa: E402
from firefly.analysis.outliers import MANY, bad_points  # noqa: E402
from firefly.prior import archive, ephemeris_source  # noqa: E402
from firefly.utils.constants import AU, R_JUP, R_SUN  # noqa: E402


ZERO = 2400000.


def depth(t, f, dip, keep):
    '''(depth over the archive's, its error from the scatter of the residuals) of a least-squares fit with a quadratic baseline.'''
    x = (t - t.mean()) / np.ptp(t)
    A = np.column_stack([dip, np.ones_like(x), x, x ** 2])[keep]
    c, *_ = np.linalg.lstsq(A, f[keep], rcond=None)
    left = f[keep] - A @ c
    return c[0] / c[1], np.sqrt(np.linalg.inv(A.T @ A)[0, 0] * left.var()) / c[1]


def row(t, f, shape, seed):
    phase = np.linspace(-0.25, 0.25, 20001) * shape.per
    late, shape.t0 = shape.t0, 0.
    lasts = np.ptp(phase[batman.TransitModel(shape, phase).light_curve(shape) < 1]) * 1440                 # minutes
    shape.t0 = late
    rng = np.random.default_rng(seed)
    model = batman.TransitModel(shape, t).light_curve(shape)
    dip, whole = model - 1, np.ones(len(t), bool)
    bad = bad_points(t, f, lasts)
    d0, e0 = depth(t, f, dip, whole)
    d1, e1 = depth(t, f, dip, ~bad)
    out = dict(points=len(t), cadence=np.median(np.diff(t)) * 86400, bad=bad.sum(), share=bad.mean(), low=(f[bad] < np.median(f)).sum(), depth_all=d0, error_all=e0, depth_kept=d1, error_kept=e1)
    slope = (model < 1) & (np.abs(np.gradient(model)) > 0.2 * np.abs(np.gradient(model)).max())             # ingress and egress
    sigma = np.median(np.abs(np.diff(f))) / 0.6745 / 2 ** 0.5
    white = bad_points(t, model + rng.normal(0, sigma, len(t)), lasts)
    scale = 0.02 / max(-dip.min(), 1e-9)
    deep = bad_points(t, 1 + dip * scale + rng.normal(0, 1e-4, len(t)), lasts)
    out.update(white=white.sum(), deep=deep.sum(), slope=slope.sum(), slope_lost=(white & slope).sum() + (deep & slope).sum())
    if not bad.any():
        n = max(1, round(0.01 * len(t)))
        put = rng.choice(len(t), n, replace=False)
        g = f.copy()
        g[put] += sigma * np.exp(rng.uniform(np.log(8), np.log(100), n)) * np.where(rng.random(n) < 0.9, -1, 1)
        found = bad_points(t, g, lasts)
        d2, _ = depth(t, g, dip, ~found)
        out.update(put=n, found=(found[put]).sum(), depth_back=d2)
    return out


def shape_of(planet, middle):
    p = archive.catalog.nasa[archive.catalog.nasa.pl_name == planet].iloc[0]
    eph, _, _ = ephemeris_source.candidates(planet, archive.catalog)
    shape = transit_shape(eph.P, p.pl_radj * R_JUP / (p.st_rad * R_SUN), p.pl_orbsmax * AU / (p.st_rad * R_SUN), p.pl_orbincl)
    shape.t0 = eph.nearest(middle)[0] - ZERO
    return shape


def jwst(audits):
    seen = set()
    for folder in audits:
        table = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(folder, 'audit_*.csv'))])
        for r in table[(table.state == 'read') & (table.holds == 'transit')].itertuples():
            path = os.path.join(folder, 'curves', r.obs_id, f'{r.obs_id}.csv')
            if (r.obs_id, r.planet) not in seen and r.planet != 'WASP-39 b' and os.path.exists(path):
                seen.add((r.obs_id, r.planet))
                yield r.obs_id, r.planet, f'{r.instrument} {r.filters}', pd.read_csv(path)


def tess(folders):
    best = {}
    for path in sorted(p for folder in folders for p in glob.glob(os.path.join(folder, '**', '*.zip'), recursive=True)):
        try:
            names = zipfile.ZipFile(path).namelist()
        except (zipfile.BadZipFile, OSError):
            continue
        cut = [n for n in names if re.search(r'tess[^/]*/split_curve_\d+\.csv$', n)]
        if len(cut) > len(best.get(names[0].split('/')[0], ('', []))[1]):
            best[names[0].split('/')[0]] = path, cut
    for planet, (path, cut) in best.items():
        with zipfile.ZipFile(path) as z:
            for name in cut:
                yield '/'.join(name.split('/')[-2:]), planet, 'TESS', pd.read_csv(z.open(name))


if __name__ == '__main__':
    which, home, out, *folders = [os.path.abspath(os.path.expanduser(p)) if i else p for i, p in enumerate(sys.argv[1:])]
    os.chdir(home)
    archive.catalog.load()
    rows, shapes = [], {}
    for name, planet, mode, d in dict(jwst=jwst, tess=tess)[which](folders):
        d = d.dropna(subset=['Time', 'Flux']).sort_values('Time')
        t, f = d.Time.to_numpy() - ZERO, d.Flux.to_numpy()
        if len(t) < 50:
            continue
        try:
            shape = shape_of(planet, np.median(t) + ZERO)
        except IndexError:
            continue
        dip = batman.TransitModel(shape, t).light_curve(shape) - 1
        if (dip < 0).sum() < 10 or (dip == 0).sum() < 10:
            continue
        rows.append(dict(obs=name, planet=planet, mode=mode, **row(t, f, shape, zlib.crc32((planet + name).encode()))))
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    print(len(d), 'curves of', d.planet.nunique(), 'planets;', d.bad.sum(), 'points left out of', (d.bad > 0).sum(), 'curves')
    print(f'1. white noise: {d.white.sum()} and {d.deep.sum()} (2% deep, 100 ppm) of {d.points.sum()} points left out ({d.white.sum() / d.points.sum():.4%}, {d.deep.sum() / d.points.sum():.4%}); on the slopes {d.slope_lost.sum()} of {2 * d.slope.sum()} ({d.slope_lost.sum() / 2 / d.slope.sum():.4%})')
    known = d[d.error_all < 0.2]
    clean = known[(known.error_kept > 0.9 * known.error_all) & (known.share <= MANY)]
    moved = (clean.depth_kept - clean.depth_all).abs() > clean.error_all
    print(f'B. {len(clean)} curves in which no bad point has weight: moved by over 1 error {moved.sum()} ({moved.mean():.1%})', clean[moved].planet.tolist())
    p = d[d.put.notna() & (d.error_all < 0.2)]
    back = (p.depth_back - p.depth_all).abs() < p.error_all
    print(f'3. put into {len(p)} curves: found {p.found.sum():.0f} of {p.put.sum():.0f} ({p.found.sum() / p.put.sum():.1%}); depth back within 1 error in {back.sum()} ({back.mean():.1%})')
    many = d[d.share > MANY]
    m = many[(many.error_all < 0.2) | (many.error_kept < 0.2)]
    near = (m.depth_kept - 1).abs() < (m.depth_all - 1).abs()
    print(f'4. {len(many)} curves with many, {len(m)} with a depth known to 20%: nearer to the archive {near.sum()}, further {(~near).sum()}')
    w = d[d.planet == 'WD 1856+534 b']
    if len(w):
        print(w[['obs', 'points', 'cadence', 'bad', 'depth_all', 'error_all', 'depth_kept', 'error_kept']].round(4).to_string(index=False))
    print('C, D, E. the same planet and mode more than once: the scatter of the depths over their errors from all points')
    better = worse = same = 0
    for (planet, mode), g in d[(d.error_all < 0.5)].groupby(['planet', 'mode']):
        if len(g) < 2 or not g.bad.any():
            continue
        e = np.sqrt(g.error_all ** 2 + 1e-12)
        spread = lambda x: np.sqrt(np.average((x - np.average(x, weights=1 / e ** 2)) ** 2, weights=1 / e ** 2)) / (1 / np.sqrt((1 / e ** 2).mean()))  # noqa: E731
        a, b = spread(g.depth_all), spread(g.depth_kept)
        shift = (np.average(g.depth_kept, weights=1 / e ** 2) - np.average(g.depth_all, weights=1 / e ** 2)) * np.sqrt((1 / e ** 2).sum())
        better, worse, same = better + (b < 0.98 * a), worse + (b > 1.02 * a), same + (0.98 * a <= b <= 1.02 * a)
        print(f'   {planet:16s} {mode[:34]:34s} {len(g):4d} curves, {g.bad.sum():5d} points out: {a:.3f} -> {b:.3f} ({b / a - 1:+.1%}), mean depth moved by {shift:+.2f} errors')
    print(f'   better by over 2%: {better}, worse: {worse}, the same: {same}')
