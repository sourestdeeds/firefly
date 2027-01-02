"""
ADR 0050 by what a run reports: the medians of posterior.csv with the error on the side of the truth, beside the highest-likelihood values that `inject.py read` scores (what a run reported before 0.52).
    python -I reported.py <arm folder> [<arm folder>]      two arms are also compared injection by injection
"""
import csv, glob, io, json, math, os, sys, zipfile
import numpy as np, pandas as pd

NAMES = {'rp/r*': 'k', 'a/r*': 'a', 'b': 'b'}
LABEL = {'k': 'Rp/R*', 'a': 'a/R*', 'b': 'b'}


def medians(out):
    rows = []
    for f in sorted(f for f in glob.glob(os.path.join(out, '[0-9]*')) if os.path.isdir(f)):
        zips = glob.glob(os.path.join(glob.escape(f), 'firefly*', 'folded', '*.zip'))
        truth = json.load(open(f + '/truth.json'))
        row = dict(number=truth['number'], star=truth['star'], **{f'true_{p}': truth[p] for p in 'kab'})
        with zipfile.ZipFile(zips[0]) as z:
            at = lambda end: [n for n in z.namelist() if n.endswith(end)]
            v = json.loads(z.read(at('verdict.json')[0]))
            row.update(grade=v['grade'], beta=v.get('facts', {}).get('beta'), chi2=v.get('facts', {}).get('chi2'))
            if at('output_parameters/posterior.csv'):
                for r in csv.DictReader(io.StringIO(z.read(at('output_parameters/posterior.csv')[0]).decode())):
                    if r['Parameter'] in NAMES:
                        p = NAMES[r['Parameter']]
                        m, lo, up = (float(r[c]) for c in ('Median', 'Lower_error', 'Upper_error'))
                        row[p], row[f'e_{p}'] = m, up if truth[p] > m else lo
                        row[f'z_{p}'] = (m - truth[p]) / row[f'e_{p}'] if row[f'e_{p}'] else math.copysign(math.inf, m - truth[p])        # a sampler that collapsed on a point
        rows.append(row)
    return pd.DataFrame(rows)


def lines(d, title):
    print(f'{title}: {len(d)} fits')
    for p in 'kab':
        z = d[f'z_{p}'].dropna()
        off = (d[p] / d[f'true_{p}'] - 1).median() if p != 'b' else (d.b - d.true_b).median()
        # the factor by which the errors would have to grow for 68% to hold the truth
        print(f'  {LABEL[p]:6s} n={len(z):3d}  |z|<1 {(z.abs() < 1).mean():5.1%}  <2 {(z.abs() < 2).mean():5.1%}  <3 {(z.abs() < 3).mean():5.1%}  median z {z.median():+.2f}  median {"difference" if p == "b" else "offset"} {off:+.4f}  errors too small by {z.abs().quantile(.683):.2f}')


if __name__ == '__main__':
    arms = [medians(os.path.expanduser(a)) for a in sys.argv[1:]]
    for a, d in zip(sys.argv[1:], arms):
        ok = d[d.grade != 'no valid solution'].copy()
        lines(ok, os.path.basename(a) + ', every star')
        lines(ok[ok.star != 'HD 3167 b'], '  without HD 3167 b')
        far = d[['z_k', 'z_a', 'z_b']].abs().max(axis=1) > 3
        for name, s in (('within 3 errors', d[~far]), ('over 3 errors off', d[far])):
            print(f'  {name:18s} {len(s):3d}: ' + ', '.join(f'{g} {(s.grade == g).sum()}' for g in ('no valid solution', 'questionable solution', 'no inconsistency found')))
        print(f'  b within 0.2 of the truth: {((ok.b - ok.true_b).abs() < 0.2).mean():.1%}')
        g = ok.groupby('star')
        t = pd.DataFrame({'n': g.size(), **{f'{LABEL[p]} <1': g[f'z_{p}'].apply(lambda z: (z.abs() < 1).mean()) for p in 'kab'}, 'median z Rp/R*': g.z_k.median(), 'offset Rp/R* %': g.apply(lambda s: 100 * (s.k / s.true_k - 1).median(), include_groups=False),
                          'scale Rp/R*': g.z_k.apply(lambda z: z.abs().quantile(.683)), 'beta': g.beta.median(), 'chi2': g.chi2.median()})
        print(t.round(2).to_string(), '\n')
    if len(arms) == 2:
        m = arms[0].merge(arms[1], on='number', suffixes=('_0', '_1'))
        for p in 'kab':
            d0, d1 = (m[f'{p}_0'] - m[f'true_{p}_0']).abs(), (m[f'{p}_1'] - m[f'true_{p}_1']).abs()
            print(f'{LABEL[p]}: the second arm is nearer to the truth in {(d1 < d0).sum()} of {len(m)}; median distance {d0.median():.5f} -> {d1.median():.5f}; its errors {(m[f"e_{p}_1"] / m[f"e_{p}_0"]).median():.2f} times those of the first')
