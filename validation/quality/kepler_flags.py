"""The test of ADR 0082: do the flagged points of Kepler long cadence curves look like their unflagged neighbours?
python -I kepler_flags.py <folder of _llc.fits files> <koi.csv> <out prefix>"""
import glob, os, sys, warnings
from multiprocessing import Pool
import numpy as np, pandas as pd
from astropy.io import fits
warnings.simplefilter('ignore')
CADENCE = 0.0204337
OPEN = (16, 128, 1024, 2048, 8192, 131072, 262144)      # those the manual does not mark as left empty by the pipeline
N = 4
mad = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))


def read(f):
    with fits.open(f) as h:
        d, kid, q = h[1].data, h[0].header['KEPLERID'], h[0].header['QUARTER']
        t, y, e, s = (np.asarray(d[c], float) for c in ('TIME', 'PDCSAP_FLUX', 'PDCSAP_FLUX_ERR', 'SAP_QUALITY'))
    s = s.astype(int)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e)
    return kid, q, t[ok], y[ok] / np.median(y[ok]), e[ok] / np.median(y[ok]), s[ok], len(ok), [(b, int((s & b > 0).sum()), int(((s & b > 0) & ok).sum())) for b in [1 << k for k in range(19)]]


def phase(t, p):
    return (t - p.koi_time0bk + p.koi_period / 2) % p.koi_period - p.koi_period / 2


def distances(t, y, flagged, inside):
    """Of each point from a quadratic through its N unflagged neighbours on either side, itself left out; NaN if one is in a transit, or they span over 9 h."""
    good = np.flatnonzero(~flagged)
    z = np.full(len(t), np.nan)
    for i in range(len(t)):
        k = np.searchsorted(good, i)
        after = k + 1 if k < len(good) and good[k] == i else k
        near = np.r_[good[max(k - N, 0):k], good[after:after + N]]
        if len(near) < 2 * N or inside[i] or inside[near].any() or t[near[-1]] - t[near[0]] > 0.375:
            continue
        x = (t[near] - t[i]) / CADENCE
        z[i] = y[i] - np.linalg.lstsq(np.c_[np.ones(2 * N), x, x * x], y[near], rcond=None)[0][0]
    return z


def transits(t, y, e, s, p, others):
    """Every transit with a baseline: points in units of the baseline, less a quadratic made from the unflagged points outside transit."""
    half = p.koi_duration / 24 / 2
    n = np.round((t - p.koi_time0bk) / p.koi_period)
    ph = phase(t, p)
    out = []
    for m in np.unique(n[np.abs(ph) < half]):
        w = (n == m) & (np.abs(ph) < min(4 * half, 0.4 * p.koi_period)) & ~others
        base = w & (np.abs(ph) > 1.15 * half) & (s == 0)
        if (base & (ph < 0)).sum() < 4 or (base & (ph > 0)).sum() < 4:
            continue
        c = np.polyfit(ph[base], y[base], 2, w=1 / e[base])
        out.append(pd.DataFrame(dict(transit=int(m), ph=ph[w] / half, r=y[w] / np.polyval(c, ph[w]) - 1, e=e[w], s=s[w])))
    return out


def star(a):
    files, koi = a
    pts, trs, counts = [], [], []
    for f in files:
        kid, q, t, y, e, s, total, bits = read(f)
        mine = koi[koi.kepid == kid]
        inside = np.zeros(len(t), bool)
        for p in mine.itertuples():
            inside |= np.abs(phase(t, p)) < 0.65 * p.koi_duration / 24
        z = distances(t, y, s != 0, inside)
        rms = mad(z[(s == 0) & np.isfinite(z)])
        pts.append(pd.DataFrame(dict(kid=kid, q=q, s=s, z=z / rms, inside=inside)))
        counts += [(kid, q, total, *b) for b in bits]
        p = mine.sort_values('koi_depth').iloc[-1]
        others = np.zeros(len(t), bool)
        for o in mine[mine.kepoi_name != p.kepoi_name].itertuples():
            others |= np.abs(phase(t, o)) < 0.65 * o.koi_duration / 24
        trs += transits(t, y, e, s, p, others)
    tr = pd.concat(trs, ignore_index=True).assign(kid=kid) if trs else pd.DataFrame()
    return pd.concat(pts, ignore_index=True), tr, counts


if __name__ == '__main__':
    folder, koi, prefix = sys.argv[1:]
    koi = pd.read_csv(koi)
    by = {}
    for f in sorted(glob.glob(folder + '/*_llc.fits')):
        by.setdefault(int(os.path.basename(f)[4:13]), []).append(f)
    with Pool(3) as pool:
        res = pool.map(star, [(v, koi) for v in by.values()], 1)
    pts, tr = pd.concat([r[0] for r in res], ignore_index=True), pd.concat([r[1] for r in res], ignore_index=True)
    cnt = pd.DataFrame([c for r in res for c in r[2]], columns=['kid', 'q', 'total', 'bit', 'n', 'finite'])
    print(len(by), 'stars', sum(map(len, by.values())), 'files', cnt.groupby(['kid', 'q']).total.first().sum(), 'cadences; with a flux', len(pts), 'of them flagged', int((pts.s != 0).sum()))
    print(cnt.groupby('bit')[['n', 'finite']].sum().query('n > 0').to_string())
    out = pts[np.isfinite(pts.z)]
    ref = out[out.s == 0].z
    far0 = 100 * (ref.abs() > 5).mean()
    print(f'\n1. outside transit. Unflagged: {len(ref)} points, {far0:.3f}% beyond 5, scatter {mad(ref):.3f}, median {ref.median():+.3f}')
    good = []
    for b in OPEN:
        z = out[out.s == b].z                                     # this flag and no other
        if not len(z):
            print(f'{b:7d} no points'); continue
        far, sc, md = 100 * (z.abs() > 5).mean(), mad(z) / mad(ref), z.median()
        met = len(z) >= 200 and far <= far0 + 0.1 and sc < 1.1 and abs(md) <= 0.1
        good += [b] * int(met)
        print(f'{b:7d} {len(z):6d} points, {far:6.3f}% beyond 5, scatter {sc:.3f}, median {md:+.3f}  {"MET" if met else "not met"}')
    # 2: against the middle of the folded transit of the unflagged points, in bins of a tenth of half a duration
    tr['bin'] = np.floor(tr.ph.abs() / 0.1).astype(int) * np.where(tr.ph < 0, -1, 1)
    tin = tr[tr.ph.abs() < 1].copy()
    un = tin[tin.s == 0].groupby(['kid', 'bin']).r
    tin = tin.join(un.median().rename('mid'), on=['kid', 'bin']).join(un.apply(mad).rename('sc'), on=['kid', 'bin']).join(un.size().rename('m'), on=['kid', 'bin'])
    tin = tin[(tin.m >= 10) & (tin.sc > 0)]
    tin['z'] = (tin.r - tin.mid) / tin.sc
    ref = tin[tin.s == 0].z
    print(f'\n2. within transit. Unflagged: {len(ref)} points, scatter {mad(ref):.3f}, median {ref.median():+.3f}')
    kept = []
    for b in good:
        z = tin[tin.s == b].z
        met = len(z) >= 50 and abs(z.median()) <= 0.15 and mad(z) / mad(ref) < 1.15
        kept += [b] * int(met)
        print(f'{b:7d} {len(z):6d} points, scatter {mad(z) / mad(ref):.3f}, median {z.median():+.3f}, {100 * (z.abs() > 5).mean():.2f}% beyond 5 (unflagged {100 * (ref.abs() > 5).mean():.2f}%)  {"MET" if met else "not met"}')
    ok = sum(kept)
    use = (tr.s & ~ok) == 0
    i0, i1 = ((tr.s == 0) & (tr.ph.abs() < 1)).sum(), (use & (tr.ph.abs() < 1)).sum()
    print(f'\nflags kept: {kept}\n3. points within a transit {i0} -> {i1} (+{100 * (i1 / i0 - 1):.2f}%)')
    # 4: the depth of each transit as a scale of the star's folded shape
    def spread(d):
        d = d[d.ph.abs() < 1]
        shape = d[d.s == 0].groupby('bin').r.median()
        d = d.join(shape.rename('m2'), on='bin').dropna(subset=['m2'])
        g = d.assign(a=d.r * d.m2 / d.e ** 2, b=d.m2 ** 2 / d.e ** 2).groupby('transit')[['a', 'b']].agg(['sum', 'size'])
        g = g[g[('a', 'size')] >= 3]
        k, err = g[('a', 'sum')] / g[('b', 'sum')], g[('b', 'sum')] ** -0.5
        return mad((k - k.median()) / err), np.median(err), len(k)
    rows = [(kid, *spread(d[d.s == 0]), *spread(d[(d.s & ~ok) == 0])) for kid, d in tr.groupby('kid')]
    r = pd.DataFrame(rows, columns=['kid', 'spread0', 'err0', 'n0', 'spread1', 'err1', 'n1']); r['change'] = r.spread1 / r.spread0 - 1
    print(f'4. spread of the depths over their errors: {int((r.change < -0.02).sum())} stars fall by over 2%, {int((r.change > 0.02).sum())} rise, {int((r.change.abs() <= 0.02).sum())} the same; middle change {100 * r.change.median():+.2f}%; error of a depth {100 * (r.err1 / r.err0 - 1).median():+.2f}%')
    r.to_csv(prefix + '_depths.csv', index=False)
