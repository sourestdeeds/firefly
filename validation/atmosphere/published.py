"""
ADR 0079: how far the radii of broad bands differ in published transmission spectra (NASA's table `transitspec`), in scale heights.

    python -I published.py fetch <folder>         # the two tables
    python -I published.py limit <folder> [<share of a band that has to be covered>]         # the limit from the first half of the planets, and criterion 1 on the second
"""
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis import atmosphere  # noqa: E402

TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
EDGES = (0.4, 0.55, 0.7, 0.85, 1.1, 1.7, 3., 4., 5.)


def ask(query):
    r = requests.get(TAP, params=dict(query=query, format='csv'), timeout=600)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text), low_memory=False)


def bands(spectra, planets, covered=0.):
    '''
    One row for each planet, paper and broad band: its radius and error, and the scale height. With `covered`, only bands of which the points cover at least that share: single lines, where an
    escaping atmosphere is far larger, are then left out.
    '''
    d = spectra.copy()
    depth, up, down = (pd.to_numeric(d[c], errors='coerce') for c in ('plntransdep', 'plntransdeperr1', 'plntransdeperr2'))
    k, k1, k2 = (pd.to_numeric(d[c], errors='coerce') for c in ('plnratror', 'plnratrorerr1', 'plnratrorerr2'))
    from_depth = np.sqrt(depth / 100)                                        # the table gives the depth in percent
    d['k'] = k.fillna(from_depth)
    d['e'] = ((k1.abs() + k2.abs()) / 2).fillna((up.abs() + down.abs()) / 200 / 2 / from_depth / 1.0)
    d['band'] = pd.cut(pd.to_numeric(d.centralwavelng, errors='coerce'), EDGES, labels=False)
    d = d[(d.k > 0) & (d.e > 0) & d.band.notna()]
    rows = []
    for (planet, paper, band), g in d.groupby(['plntname', 'plntranreflink', 'band']):
        if pd.to_numeric(g.bandwidth, errors='coerce').sum() < covered * (EDGES[int(band) + 1] - EDGES[int(band)]):
            continue
        w = 1 / g.e ** 2
        rows.append(dict(planet=planet, paper=paper, band=int(band), k=float(np.average(g.k, weights=w)), e=float(w.sum() ** -0.5), points=len(g)))
    out, table = pd.DataFrame(rows), planets.drop_duplicates('pl_name').set_index('pl_name')
    height = {}
    for p in out.planet.unique():
        if p in table.index:
            r = table.loc[p]
            height[p] = atmosphere.of_planet(r, r.pl_ratdor if np.isfinite(r.pl_ratdor) else r.pl_orbsmax * 215.032 / r.st_rad)
    return out.assign(height=out.planet.map(height))


def compared(table, most):
    rows = []
    for (planet, paper), g in table.groupby(['planet', 'paper']):
        for c in atmosphere.compare({r.band: (r.k, r.e) for r in g.itertuples()}, g.height.iloc[0], most):
            rows.append(dict(c, planet=planet, paper=paper))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    what, folder = sys.argv[1], Path(sys.argv[2]).expanduser()
    if what == 'fetch':
        ask('select plntname,plntranreflink,centralwavelng,bandwidth,plntransdep,plntransdeperr1,plntransdeperr2,plnratror,plnratrorerr1,plnratrorerr2,facility,instrument from transitspec').to_csv(folder / 'transitspec.csv', index=False)
        ask('select pl_name,pl_bmassj,pl_bmassjerr2,pl_bmassprov,pl_radj,pl_ratdor,pl_orbsmax,st_teff,st_rad from pscomppars').to_csv(folder / 'planets.csv', index=False)
    else:
        table = bands(pd.read_csv(folder / 'transitspec.csv', low_memory=False), pd.read_csv(folder / 'planets.csv'), float(sys.argv[3]) if len(sys.argv) > 3 else 0.)
        print(f'{table.planet.nunique()} planets, {table.groupby(["planet", "paper"]).ngroups} papers, {len(table)} bands; {table[table.height.notna()].planet.nunique()} planets with a scale height')
        table = table[table.height.notna()]
        names = sorted(table.planet.unique())
        first, second = table[table.planet.isin(names[0::2])], table[table.planet.isin(names[1::2])]
        for n in range(2, 16):
            a, b = compared(first, n), compared(second, n)
            print(f'{n:3d} scale heights: named {a.far.sum()} of {len(a)} ({100 * a.far.mean():.1f}%) in the first half, {b.far.sum()} of {len(b)} ({100 * b.far.mean():.1f}%) in the second')
