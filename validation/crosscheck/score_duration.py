"""
ADR 0071, step 1: the acceptance test of the duration measured in the lightcurves.

    python -I score_duration.py inject <store of validation/injection> <n>        # criterion 1: transits of known duration put into real TESS curves
    python -I score_duration.py fits <runs folder> <features.csv> <out.csv>        # criteria 2 and 3: our saved fits (features.csv from validation/verdict/features.py)
"""
import glob
import json
import math
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
LIMIT = 20.
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parent / 'injection')]
from firefly.analysis import duration  # noqa: E402


def cut(t, f, e, P, t0, half):
    '''The transits of a sector as separate curves, `half` days on either side.'''
    epoch = np.round((t - t0) / P)
    out = []
    for n in np.unique(epoch):
        near = (epoch == n) & (np.abs(t - t0 - n * P) < half) & np.isfinite(f) & np.isfinite(e)
        inside = near & (np.abs(t - t0 - n * P) < half / 6)
        if near.sum() > 60 and inside.sum() > 10:
            out.append((t[near], f[near], e[near]))
    return out


def inject(store, number, first):
    '''One injection of ADR 0050's kind: (truth, measured, b, S/N), with a first idea `first` times the truth, or None if the sector has no whole transit.'''
    import inject as tool
    from firefly.utils.constants import AU, R_JUP, R_SUN
    star = list(tool.STARS)[number % len(tool.STARS)]
    archive = pd.read_csv(glob.glob(f'{store}/archives/nasa*')[0]).set_index('pl_name').loc[star]
    sectors = sorted(glob.glob(os.path.join(glob.escape(os.path.join(store, star)), '*.csv')))
    table = pd.read_csv(sectors[np.random.default_rng(5000 + number).integers(len(sectors))])
    P = float(archive.pl_orbper)
    t0 = float(archive.pl_tranmid) + tool.SHIFT * P
    truth = tool.shape(number, float(archive.pl_radj) * R_JUP / (float(archive.st_rad) * R_SUN), float(archive.pl_orbsmax) * AU / (float(archive.st_rad) * R_SUN))
    t, f, e = (table.iloc[:, i].to_numpy(float) for i in range(3))
    t0 += round((np.nanmedian(t) - t0) / P) * P
    f = f * tool.transit(t, t0, P, truth, json.load(open(os.path.join(store, star, 'star.json')))['u'])
    minutes = duration.of_geometry(P, truth['k'], truth['a'], truth['inc'])
    curves = cut(t, f, e, P, t0, min(6 * minutes / 1440, 0.15 * P))
    return dict(star=star, number=number, k=truth['k'], b=truth['b'], truth=minutes, first=first, **{k: v for k, v in (duration.measure(curves, P, t0, minutes * first) or {}).items()}) if curves else None


def of_run(path):
    '''(fitted, measured, its error) in minutes from a run's zip, by the package's own code, for the filter where they differ most; None if it holds no split curves.'''
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as scratch:
        names = [n for n in z.namelist() if re.search(r'(split_curve_\d+\.csv|data_paths\.csv|Complete_results\.csv|/[^/]* Priors\.csv)$', n)]
        z.extractall(scratch, names)
        folder = os.path.join(scratch, [n for n in names if n.endswith('output_parameters/Complete_results.csv')][0].split('/output_parameters')[0])
        table = pd.read_csv(os.path.join(folder, 'output_parameters', 'Complete_results.csv'), dtype=str)
        best = table.drop_duplicates('Parameter').set_index('Parameter')['Best']
        P, a, inc = (float(best[p]) for p in ('P', 'a/r*', 'inc'))
        ecc, w = (float(best[p]) if p in best else v for p, v in (('ecc', 0.), ('w', 90.)))
        t0 = float(pd.read_csv(glob.glob(os.path.join(glob.escape(folder), '* Priors.csv'))[0]).set_index('Parameter').loc['t0', 'Input_A'])
        paths = pd.read_csv(os.path.join(folder, 'data_paths.csv'))
        worst = None
        for f, rows in paths.groupby('Filter'):
            curves = []
            for p in rows.Path:
                here = os.path.join(scratch, *Path(p).parts[Path(p).parts.index('firefly') + 1:])
                if os.path.exists(here):
                    c = pd.read_csv(here).dropna()
                    curves.append(tuple(c.iloc[:, i].to_numpy(float) for i in range(3)))
            rp = table[(table.Parameter == 'rp/r*') & (table.Filter.astype(str) == str(f))]
            if not curves or rp.empty:
                continue
            fitted = duration.of_geometry(P, float(rp.Best.iloc[0]), a, inc, ecc, w)
            found = duration.measure(curves, P, t0, fitted if math.isfinite(fitted) else 120.)
            if found and found['snr'] > 7.1 and math.isfinite(fitted) and (worst is None or abs(fitted / found['duration'] - 1) > abs(worst[0] / worst[1] - 1)):
                worst = (fitted, found['duration'], found['error'], found['snr'])
        return worst


if __name__ == '__main__':
    if sys.argv[1] == 'inject':
        rows = [r for n in range(int(sys.argv[3])) if (r := inject(os.path.expanduser(sys.argv[2]), n, (1., 1 / 1.5, 1.5)[n % 3]))]
        d = pd.DataFrame(rows)
        d['off'] = d.duration / d.truth - 1
        good = d[(d.snr >= 20) & (d.b < 0.8)]
        passed = (good.off.abs() < 0.03) | ((good.duration - good.truth).abs() < 3 * good.error)
        print(f'{len(d)} injections, {len(good)} with S/N of 20 or more and b under 0.8: within 3% or 3 errors {passed.mean():.1%}; off by (median, 68%, 95% of the size) {good.off.median():+.3f} {good.off.abs().quantile(.68):.3f} {good.off.abs().quantile(.95):.3f}')
        print(f'more than {duration.TOLERANCE:.0%} and {duration.SIGMA:g} errors off (a false alarm in the verdict): {sum(duration.differs(r.truth, dict(duration=r.duration, error=r.error)) for r in good.itertuples())}')
        print(good[~passed][['star', 'number', 'k', 'b', 'first', 'truth', 'duration', 'error', 'snr']].round(3).to_string(index=False))
    else:
        runs, table = os.path.expanduser(sys.argv[2]), pd.read_csv(sys.argv[3]).drop_duplicates(['planet', 'k', 'a', 'inc'])
        rows = []
        for r in table[table.b <= 1 + table.k].itertuples():
            path = glob.glob(f'{glob.escape(os.path.join(runs, r.run))}/firefly/**/{glob.escape(r.zip)}', recursive=True)
            try:
                got = of_run(path[0]) if path else None
            except Exception as e:
                print(r.run, type(e).__name__, e)
                continue
            if got:
                far = r.true_a == r.true_a and ((abs(r.a / r.true_a - 1) > .10) or (abs(r.k / r.true_k - 1) > .05) or (abs(r.inc - r.true_inc) > 5))
                rows.append(dict(run=r.run, planet=r.planet, a=r.a, fitted=got[0], measured=got[1], error=got[2], snr=got[3], ratio=got[0] / got[1], flagged=duration.differs(got[0], dict(duration=got[1], error=got[2])),
                                 truth='no consensus' if r.true_a != r.true_a else 'far' if far else 'near'))
        d = pd.DataFrame(rows)
        d.to_csv(sys.argv[4], index=False)
        print(pd.crosstab(d.truth, d.flagged).to_string())
        print(f'with S/N of {LIMIT:g} or more, the limit that the amendment of ADR 0071 tried and gave up:')
        print(pd.crosstab(d.truth, d.flagged & (d.snr >= LIMIT)).to_string())
        print(d[d.flagged].round(3).to_string(index=False, max_colwidth=50))
