"""
One-off: cut the cached exoplanet archives down to a few planets so the parity
tests need no network. Usage: python make_fixtures.py <dir with *.csv.gz>
"""
import sys
from pathlib import Path
import pandas as pd

PLANETS = ['WASP-39', 'WASP-43', 'WASP-100', 'WASP-18', 'WASP-126']
NAME_COLS = ['pl_name', 'name', '# name', 'NAME']
out = Path(__file__).parent / 'fixtures'
for name in ['nasa', 'eu', 'oec', 'org', 'kep']:
    df = pd.read_csv(Path(sys.argv[1]) / f'{name}.csv.gz', low_memory=False)
    col = next((c for c in NAME_COLS if c in df.columns), None)
    if col is None:
        keep = df.head(5)
    else:
        text = df[col].astype(str)
        keep = df[text.str.match('|'.join(p + r'\b' for p in PLANETS))]
    keep.to_csv(out / f'{name}.csv.gz', index=False, compression={'method': 'gzip', 'mtime': 0})
    print(name, col, len(df), '->', len(keep))
