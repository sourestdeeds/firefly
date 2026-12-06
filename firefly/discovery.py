"""
Looking at what MAST holds for a planet.

@author: Stephen Charles
"""
import warnings

from astroquery.mast import Observations as obs
from natsort import natsorted
from pandas import Categorical
from rich import print
from tabulate import tabulate

from . import archive as archives


def mast(exoplanet):
    '''
    Print every TESS time-series product MAST has for a planet.

    `exoplanet` is a planet name, matched to the closest NASA archive name with
    a warning if it is not exact. Prints a table of products and returns None.
    '''
    archives.catalog.load()
    highest, ratios = archives.catalog.search(exoplanet)
    if highest[1]!=100:
        warnings.warn(f"Exoplanet '{exoplanet}' not found. Using closest match: '{highest[0]}' (similarity: {highest[1]}%)")
        print(f"WARNING! Exoplanet '{exoplanet}' not found. Using closest match: '{highest[0]}' (similarity: {highest[1]}%)")
        print(f"Other alternatives: {', '.join([f'{name} ({score}%)' for name, score in ratios[1:min(4, len(ratios))]])}")
    exoplanet = highest[0]
    tic_id = archives.catalog.tic(exoplanet).replace('TIC ', '')
    print(f'\nSearching MAST for {exoplanet} (TIC {tic_id}).')
    search = obs.query_criteria(dataproduct_type=['timeseries'],
                                project='TESS',
                                target_name=tic_id
                                ).to_pandas()
    data = search[['obs_id', 'target_name', 't_exptime',
               'provenance_name', 'project']]
    data = data.rename(columns={"obs_id": "Product",
                                "target_name": "TIC ID",
                                "t_exptime": "Cadence",
                                "provenance_name": "HLSP",
                                "project": "Mission"})
    data['Product'] = \
                Categorical(data['Product'],
                ordered=True,
                categories=natsorted(data['Product'].unique()))
    data = data.sort_values('Product')
    print(f'\nQuery from MAST returned {len(search)} '
          f'data products for {exoplanet} (TIC {tic_id}).\n')
    return print(tabulate(data, tablefmt='psql', showindex=False, headers='keys'))


