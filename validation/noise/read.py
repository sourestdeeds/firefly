"""ADR 0081: the coverage of the trials that coverage.py wrote.    python -I read.py <csv>..."""
import sys

import numpy as np
import pandas as pd

d = pd.concat([pd.read_csv(p) for p in sys.argv[1:]])
print(f'{len(d)} trials, {d.curve.nunique()} curves; slow noise found in {(d.A > 0).sum()}')
for name, words in zip(('k', 'late', 'a', 'b'), ('Rp/R*', 'mid-time', 'a/R*', 'b')):
    line = f'  {words:9s}'
    for arm in ('white', 'slow'):
        z = d[f'{arm}_{name}_z']
        line += f' | {"independent" if arm == "white" else "correlated"}: 68% interval holds {d[f"{arm}_{name}_in"].astype(bool).mean():4.0%}, |z| < 2 in {(z.abs() < 2).mean():4.0%}, median z {z.median():+.2f}, spread {1.4826 * np.median(np.abs(z - z.median())):.2f}'
    print(line + f' | error x {(d[f"slow_{name}_err"] / d[f"white_{name}_err"]).median():.2f}, distance from the truth x {(d[f"slow_{name}_z"].abs() * d[f"slow_{name}_err"]).median() / (d[f"white_{name}_z"].abs() * d[f"white_{name}_err"]).median():.2f}')
