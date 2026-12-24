"""
Looking at what MAST holds for a planet.

@author: Stephen Charles
"""

from astroquery.mast import Observations as obs
from natsort import natsorted
from pandas import Categorical
from tabulate import tabulate

from .prior import archive as archives
from .console import match_line, quiet, say


@quiet
def mast(exoplanet):
    '''
    Print a table of all TESS data available on MAST for a planet.

        >>> from firefly import mast
        >>> mast('wasp43b')

    Parameters
    ----------
    exoplanet : str
        The name of the planet, which is matched to the closest name in the NASA archive.
    '''
    archives.catalog.load()
    highest, ratios = archives.catalog.search(exoplanet)
    say(match_line(exoplanet, highest, ratios))
    exoplanet = highest[0]
    tic_id = archives.catalog.tic(exoplanet).replace('TIC ', '')
    say(f'\nSearching MAST for {exoplanet} (TIC {tic_id}).')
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
    say(f'\nQuery from MAST returned {len(search)} '
        f'data products for {exoplanet} (TIC {tic_id}).\n')
    say(tabulate(data, tablefmt='psql', showindex=False, headers='keys'))


