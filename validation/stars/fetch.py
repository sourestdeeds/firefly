"""ADR 0074: the masses and radii of the planet hosts in TIC v8 and Gaia DR3 (FLAME).    python -I fetch.py <out.csv>"""
import io
import sys
import time

import pandas as pd
import requests
from astroquery.mast import Catalogs

NASA = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'

if __name__ == '__main__':
    r = requests.get(NASA, params=dict(query='select distinct hostname,tic_id,gaia_dr3_id from pscomppars', format='csv'), timeout=300)
    r.raise_for_status()
    hosts = pd.read_csv(io.StringIO(r.text), dtype=str).drop_duplicates('hostname')
    hosts['tic'] = hosts.tic_id.str.extract(r'(\d+)')[0]
    hosts['gaia'] = hosts.gaia_dr3_id.str.extract(r'(\d+)\s*$')[0]
    print(len(hosts), 'hosts,', hosts.tic.notna().sum(), 'with a TIC number,', hosts.gaia.notna().sum(), 'with a Gaia DR3 one', flush=True)
    found, names = [], hosts.tic.dropna().unique()
    for i in range(0, len(names), 500):
        t = Catalogs.query_criteria(catalog='Tic', ID=list(names[i:i + 500])).to_pandas()
        found.append(t[['ID', 'mass', 'e_mass', 'rad', 'e_rad', 'lumclass']])
    tic = pd.concat(found).astype({'ID': str}).rename(columns={'ID': 'tic', 'mass': 'tic_mass', 'e_mass': 'tic_mass_err', 'rad': 'tic_rad', 'e_rad': 'tic_rad_err'})
    found, names = [], hosts.gaia.dropna().unique()
    for i in range(0, len(names), 500):
        q = f"select source_id,mass_flame,radius_flame,radius_flame_lower,radius_flame_upper from gaiadr3.astrophysical_parameters where source_id in ({','.join(names[i:i + 500])})"
        for wait in (0, 10, 30, 90, 180):               # it answered 503 now and then on 2026-12-24
            time.sleep(wait)
            r = requests.post(GAIA, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300)
            if r.ok:
                break
        r.raise_for_status()
        found.append(pd.read_csv(io.StringIO(r.text), dtype={'source_id': str}))
    gaia = pd.concat(found).rename(columns={'source_id': 'gaia'})
    out = hosts[['hostname', 'tic', 'gaia']].merge(tic, on='tic', how='left').merge(gaia, on='gaia', how='left')
    print(out[['tic_mass', 'tic_rad', 'mass_flame', 'radius_flame']].notna().sum().to_dict())
    out.to_csv(sys.argv[1], index=False)
