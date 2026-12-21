"""
ADR 0049: the verdict of `firefly.analysis.verdict` on every saved run, and how it compares with the published values.

    python -I score_verdict.py <runs folder> <features.csv of features.py> [<out.csv>]

The run's files are taken out of its zip into a scratch folder and judged by the package's own code, as at the end of a run.
"""
import glob
import os
import re
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.verdict import gather, judge  # noqa: E402

WANTED = re.compile(r'(output_parameters/Complete_results\.csv|output_parameters/filter_\d+_parameters/filter_\d+_full_output\.csv|fitted_lightcurves/t0_f\d+_e\d+_detrended\.csv|/[^/]* Priors\.csv|/variables\.txt|/fold_alignment\.csv)$')


def verdict(path):
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as scratch:
        members = [n for n in z.namelist() if WANTED.search(n) and 'mastDownload' not in n]
        z.extractall(scratch, members)
        folder = os.path.join(scratch, [n for n in members if n.endswith('output_parameters/Complete_results.csv')][0].split('/output_parameters')[0])
        said = open(os.path.join(folder, 'variables.txt')).read() if os.path.exists(os.path.join(folder, 'variables.txt')) else ''
        limit = re.search(r'detrending_limits=\[\[-?([\d.eE+]+),', said)
        start = time.time()
        facts = gather(folder, float(limit[1]) if limit else None, jitter='error_scaling=True' in said)
        return facts, judge(facts), time.time() - start


if __name__ == '__main__':
    runs, table = os.path.expanduser(sys.argv[1]), pd.read_csv(sys.argv[2])
    table = table.drop_duplicates(['planet', 'k', 'a', 'inc'])
    rows = []
    for r in table.itertuples():
        paths = glob.glob(f'{glob.escape(os.path.join(runs, r.run))}/firefly/**/{glob.escape(r.zip)}', recursive=True)
        facts, v, seconds = verdict(paths[0])
        rows.append(dict(run=r.run, planet=r.planet, a=r.a, inc=r.inc, k=r.k, grade=v['grade'], seconds=seconds, reasons=' '.join(v['reasons']),
                         no_transit=r.b > 1 + r.k, known=r.true_a == r.true_a,
                         far=(abs(r.a / r.true_a - 1) > .10) or (abs(r.k / r.true_k - 1) > .05) or (abs(r.inc - r.true_inc) > 5)))
    d = pd.DataFrame(rows)
    d['truth'] = np.where(d.no_transit, 'no transit', np.where(~d.known, 'no consensus', np.where(d.far, 'far', 'near')))
    print(pd.crosstab(d.truth, d.grade).to_string())
    print(f'seconds: median {d.seconds.median():.2f}, most {d.seconds.max():.2f}')
    print(d[(d.truth == 'near') & (d.grade != 'no problem found')].groupby('reasons').size().sort_values(ascending=False).head(12).to_string())
    for t in ('far', 'no consensus'):
        print(f'--- {t}')
        print(d[d.truth == t][['run', 'planet', 'a', 'grade', 'reasons']].round(2).to_string(index=False, max_colwidth=90))
    if len(sys.argv) > 3:
        d.to_csv(sys.argv[3], index=False)
