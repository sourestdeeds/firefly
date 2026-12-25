"""What each TESS QUALITY bit marks, in the SPOC light curves saved for ADR 0025.    python -I audit.py <out.csv>
Per file and bit: cadences, those with a finite PDCSAP flux, those removed by our mask for this bit alone, those within half a duration of a transit,
and how far the finite ones lie from their neighbours: z = (flux - running median of the unflagged points over 1 h) / robust scatter of the unflagged ones."""
import glob, os, sys, warnings
from multiprocessing import Pool
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter
warnings.simplefilter('ignore')
R = os.path.expanduser('~/DEV/firefly-runs/exoclock/')
MASK = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 512 | 16384
S = pd.read_csv(R + 'planet_shapes.csv')


def one(f):
    with fits.open(f) as h:
        tic, sector, d = h[0].header['TICID'], h[0].header['SECTOR'], h[1].data
        q, t, y = d['QUALITY'].astype(int), d['TIME'].astype(float), d['PDCSAP_FLUX'].astype(float)
    ok = np.isfinite(t) & np.isfinite(y)
    clean = ok & (q == 0)
    if clean.sum() < 1000:
        return []
    # neighbours: the unflagged points, a running median over 31 of them (1 h), read at the time of any point that has unflagged ones on both sides within 30 min
    tc, yc = t[clean], y[clean]
    base = median_filter(yc, 31, mode='reflect')
    rms = 1.4826 * np.median(np.abs(yc - base))
    i = np.clip(np.searchsorted(tc, t), 1, len(tc) - 1)
    near = ok & (np.abs(t - tc[i - 1]) < 1 / 48) & (np.abs(t - tc[i]) < 1 / 48)
    z = np.where(near, (y - np.interp(t, tc, base)) / rms, np.nan)
    tr = np.zeros(len(t), bool)
    for p in S[S.tic == f'TIC {tic}'].itertuples():
        ph = (t + 2457000 - p.exo_t0 + p.exo_P / 2) % p.exo_P - p.exo_P / 2
        tr |= np.abs(ph) < p.t14_min / 1440 / 2
    rows = []
    for bit in [0] + [1 << k for k in range(17)]:
        s = (q == 0) if bit == 0 else (q & bit) > 0
        only = s & ((q & MASK & ~bit) == 0)
        g = s & ok & (only | (bit == 0))
        zz, zi = z[g & ~tr & near], z[g & tr & near]
        rows.append(dict(tic=tic, sector=sector, bit=bit, n=int(s.sum()), total=len(q), finite=int((s & ok).sum()), alone=int(g.sum()), alone_transit=int((g & tr).sum()),
                         far=int(len(zz)), med=float(np.median(zz)) if len(zz) else np.nan, mad=float(1.4826 * np.median(np.abs(zz - np.median(zz)))) if len(zz) else np.nan,
                         over5=int((np.abs(zz) > 5).sum()), low5=int((zz < -5).sum()), in_n=int(len(zi)), in_over5=int((np.abs(zi) > 5).sum()),
                         mask_finite=int((ok & ((q & MASK) > 0)).sum()), mask_n=int(((q & MASK) > 0).sum()), isolated=int((only & ok & ~near).sum())))
    return rows


if __name__ == '__main__':
    F = [x for x in sorted(glob.glob(R + 'lc/**/*lc.fits', recursive=True)) if '_dl9' not in x]
    with Pool(3) as p:
        out = pd.DataFrame([r for x in p.imap_unordered(one, F, 4) for r in x])
    out.to_csv(sys.argv[1], index=False)
    print(out.groupby(['tic', 'sector']).ngroups, 'files')
    b = out[out.bit == 0]
    print('cadences', b.total.sum(), 'in the mask', b.mask_n.sum(), 'of them with a finite flux', b.mask_finite.sum())
    g = out.groupby('bit')
    s = g[['n', 'finite', 'alone', 'alone_transit', 'isolated', 'far', 'over5', 'low5', 'in_n', 'in_over5']].sum()
    s['files'] = out[out.n > 0].groupby('bit').size()
    s['% >5'] = (100 * s.over5 / s.far).round(2)
    s['mad'] = out[out.far >= 10].groupby('bit').mad.median().round(2)
    s['med'] = out[out.far >= 10].groupby('bit').med.median().round(2)
    s['ours'] = ['yes' if k & MASK else '' for k in s.index]
    print(s.to_string())
