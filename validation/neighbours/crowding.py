"""
CROWDSAP of every two-minute SPOC light curve of a list of TICs, from the headers alone (the first 40 kB of each file). ADR 0072.

    python -I crowding.py <csv with a TIC column> <out.csv>
"""
import re
import sys
import time

import pandas as pd
import requests
from astroquery.mast import Observations

URL = 'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/{}'


def card(text, name):
    m = re.search(rf'{name}\s*=\s*([0-9.Ee+-]+)', text)
    return float(m.group(1)) if m else float('nan')


def header(name):
    for wait in (0, 3, 10):
        time.sleep(wait)
        try:
            r = requests.get(URL.format(name), headers={'Range': 'bytes=0-40319'}, timeout=60, stream=True)
            r.raise_for_status()
            text = next(r.iter_content(40320)).decode('latin-1')
            r.close()
            return dict(crowdsap=card(text, 'CROWDSAP'), flfrcsap=card(text, 'FLFRCSAP'), tmag=card(text, 'TESSMAG'))
        except requests.RequestException as e:
            problem = e
    return dict(problem=str(problem)[:80])


if __name__ == '__main__':
    table, out = sys.argv[1:3]
    rows = []
    for tic in pd.read_csv(table)['TIC'].astype(str).drop_duplicates():
        try:
            found = Observations.query_criteria(obs_collection='TESS', dataproduct_type='timeseries', provenance_name='SPOC', target_name=tic).to_pandas()
        except Exception as e:
            print(tic, type(e).__name__, e, flush=True)
            rows.append(dict(TIC=tic, problem=type(e).__name__))
            continue
        names = [str(o) for o in found.get('obs_id', []) if re.fullmatch(r'tess\d+-s\d{4}-\d+-\d+-s', str(o))]
        print(tic, len(names), flush=True)
        rows += [dict(TIC=tic, file=n, **header(n + '_lc.fits')) for n in names] or [dict(TIC=tic, problem='no two-minute SPOC file')]
        pd.DataFrame(rows).to_csv(out, index=False)
