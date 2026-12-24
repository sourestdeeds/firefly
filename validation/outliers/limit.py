"""
ADR 0080, the last step: the limit, chosen on half of the planets and tried on the other.    python -I limit.py <folder with firefly/data> <audit folder>...
"""
import os
import sys
from pathlib import Path

import batman
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit  # noqa: E402

home, *folders = [os.path.abspath(os.path.expanduser(p)) for p in sys.argv[1:]]
os.chdir(home)
audit.archive.catalog.load()
LIMITS = 5, 8, 12, 20, 30
rows = []
for name, planet, mode, d in audit.jwst(folders):
    d = d.dropna(subset=['Time', 'Flux']).sort_values('Time')
    t, f = d.Time.to_numpy() - audit.ZERO, d.Flux.to_numpy()
    shape = audit.shape_of(planet, np.median(t) + audit.ZERO)
    dip = batman.TransitModel(shape, t).light_curve(shape) - 1 if len(t) else np.zeros(0)
    if len(t) < 50 or (dip < 0).sum() < 10 or (dip == 0).sum() < 10:
        continue
    grid = np.linspace(-0.25, 0.25, 20001) * shape.per
    late, shape.t0 = shape.t0, 0.
    lasts = np.ptp(grid[batman.TransitModel(shape, grid).light_curve(shape) < 1]) * 1440
    shape.t0 = late
    d0, e0 = audit.depth(t, f, dip, np.ones(len(t), bool))
    out = {}
    for limit in LIMITS:
        bad = audit.bad_points(t, f, lasts, limit)
        out[limit] = (*audit.depth(t, f, dip, ~bad), bad.sum())
    rows.append((planet, mode, d0, e0, out))
half = {p: i % 2 for i, p in enumerate(sorted({r[0] for r in rows}))}


def spread(x, e):
    w = 1 / np.asarray(e) ** 2
    return np.sqrt((w * (x - np.average(x, weights=w)) ** 2).sum() / len(x))


for h in (0, 1):
    mine = [r for r in rows if half[r[0]] == h]
    groups = {}
    for r in mine:
        if r[3] < 0.5:
            groups.setdefault(r[:2], []).append(r)
    print('first half' if h == 0 else 'second half', len(mine), 'curves,', sum(len(g) > 1 for g in groups.values()), 'planets and modes seen more than once')
    for limit in LIMITS:
        score, better, worse = 0., [], []
        for key, g in groups.items():
            if len(g) > 1:
                a, b = spread([r[2] for r in g], [r[3] for r in g]), spread([r[4][limit][0] for r in g], [r[3] for r in g])
                s = np.log((1 + b * b) / (1 + a * a))
                score += s
                (better if s < -0.02 else worse if s > 0.02 else []).append(f'{key[0]} {s:+.2f}')
        clean = [r for r in mine if r[3] < 0.2 and r[4][limit][1] > 0.9 * r[3]]
        moved = sum(abs(r[4][limit][0] - r[2]) > r[3] for r in clean)
        print(f'  limit {limit:2d}: score {score:+.3f}; better {len(better)}, worse {len(worse)}; {sum(r[4][limit][2] for r in mine)} points left out; B {moved} of {len(clean)}; {better + worse}')
