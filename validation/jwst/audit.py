"""
Can Firefly read the JWST time series that the search by position (ADR 0056) finds, and is a transit in them? Nothing is fitted.

    python -I audit.py <archive tables folder> <work folder> [<part> <parts>]     # writes audit_<part>.csv, one row for each observation and planet

Every public stage-3 time series of a host with a transiting planet is downloaded (its white-light table only) with the package's own code; the transit is measured with the check of ADR 0054.
"""
import glob
import os
import shutil
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
from firefly.prior import archive  # noqa: E402
from firefly.prior import ephemeris_source  # noqa: E402
from firefly.analysis.ephemeris import transit_shape  # noqa: E402
from firefly.analysis.preflight import contacts, curve_depth  # noqa: E402
from firefly.missions import jwst  # noqa: E402
from firefly.missions.targets import host_name  # noqa: E402
from firefly.utils.constants import AU, R_JUP, R_SUN  # noqa: E402


def transit_in(csv, planet):
    '''(what the curve holds, S/N, depth over the expected) for one planet of the host.'''
    r = archive.catalog.nasa[archive.catalog.nasa.pl_name == planet].iloc[0]
    default, _, _ = ephemeris_source.candidates(planet, archive.catalog)
    k, a = r.pl_radj * R_JUP / (r.st_rad * R_SUN), r.pl_orbsmax * AU / (r.st_rad * R_SUN)
    if default is None or not np.isfinite([k, a, r.pl_orbincl]).all():
        return 'no ephemeris or shape', np.nan, np.nan
    d = pd.read_csv(csv)
    t = d.Time.to_numpy()
    shape = transit_shape(default.P, k, a, r.pl_orbincl)
    t14 = contacts(shape)
    if not np.isfinite(t14):
        return 'the archive\'s shape is no transit', np.nan, np.nan
    centre = default.nearest(np.median(t))[0]
    half = t14 / 2880
    if t.max() < centre - half or t.min() > centre + half:
        eclipse = centre + default.P / 2 * np.sign(np.median(t) - centre)
        return ('about half an orbit from a transit' if t.min() - half < eclipse < t.max() + half else 'no transit in it'), np.nan, np.nan
    found = curve_depth(t, d['Flux'].to_numpy(), d['Flux err'].to_numpy(), centre, t14, shape)
    if found is None:
        return 'part of a transit', np.nan, np.nan
    return 'transit', found[0] / found[1], found[0]


if __name__ == '__main__':
    tables, work = (os.path.abspath(os.path.expanduser(p)) for p in sys.argv[1:3])
    part, parts = (int(v) for v in sys.argv[3:5]) if len(sys.argv) > 4 else (0, 1)
    os.makedirs(os.path.join(work, 'firefly', 'data'), exist_ok=True)
    os.chdir(work)
    for f in glob.glob(os.path.join(tables, '*.csv.gz')):
        if not os.path.exists(os.path.join('firefly', 'data', os.path.basename(f))):
            shutil.copy(f, os.path.join('firefly', 'data'))
    archive.catalog.load()
    nasa = archive.catalog.nasa.drop_duplicates('pl_name')
    motions = os.path.join(work, 'pm.csv')
    if 'sy_pmra' not in nasa and os.path.exists(motions):
        archive.catalog.nasa = nasa = nasa.merge(pd.read_csv(motions)[['pl_name', 'sy_pmra', 'sy_pmdec']], on='pl_name', how='left')
    hosts = [line.strip() for line in open(os.path.join(work, 'hosts.txt')) if line.strip()]
    rows = []
    for host in hosts[part::parts]:
        planets = [p for p in nasa.pl_name if host_name(p) == host and np.isfinite(nasa[nasa.pl_name == p].pl_radj.iloc[0])]
        if not planets:
            continue
        try:
            found = jwst.jwst_search(planets[0])
        except Exception as e:
            rows.append(dict(host=host, state=f'search failed: {type(e).__name__}: {e}'))
            continue
        for o in found[found['public']].itertuples() if len(found) else ():
            row = dict(host=host, obs_id=o.obs_id, target=o.target_name, instrument=o.instrument_name, filters=o.filters, programme=o.proposal_id)
            if jwst._bandpass(o.instrument_name, o.filters) is None:
                rows.append({**row, 'state': 'no bandpass'})
                continue
            try:
                csv, detectors = jwst.jwst_whitelight(o.obs_id, out_dir='curves')
                row['detectors'] = ' '.join(detectors)
            except Exception as e:
                rows.append({**row, 'state': f'not read: {type(e).__name__}: {str(e)[:120]}'})
                continue
            d = pd.read_csv(csv)
            for planet in planets:
                holds, snr, depth = transit_in(csv, planet)
                rows.append({**row, 'state': 'read', 'planet': planet, 'holds': holds, 'snr': snr, 'depth': depth, 'points': len(d), 'hours': (d.Time.max() - d.Time.min()) * 24, 'scatter': d['Flux err'].iloc[0]})
            pd.DataFrame(rows).to_csv(f'audit_{part}.csv', index=False)
    pd.DataFrame(rows).to_csv(f'audit_{part}.csv', index=False)
    print('done', len(rows))
