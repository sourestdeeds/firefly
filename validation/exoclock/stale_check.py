"""
ADR 0058, criterion 2: on planets where ExoClock's ephemeris is stale and NASA's is not, at which of the two predicted times is the transit?

    python -I stale_check.py <archive tables folder> <work folder> [<number of planets>]

One TESS sector each (the first 120 s SPOC one MAST lists), cut round each prediction as a run cuts it, and the S/N of the transit there (ADR 0054).
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
from firefly.prior import archive  # noqa: E402
from firefly.prior import ephemeris_source  # noqa: E402
from firefly.analysis.ephemeris import transit_shape  # noqa: E402
from firefly.analysis.preflight import MIN_SNR, contacts, measure, read_curves  # noqa: E402
from firefly.curves import CurveSet  # noqa: E402
from firefly.missions.tess import TessMission  # noqa: E402
from firefly.utils.constants import AU, R_JUP, R_SUN  # noqa: E402


def snr(csv, folder, eph, t14, shape):
    '''The S/N of the transit at the times `eph` predicts in one sector, and the measured depth over the expected.'''
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, 'curve.csv')
    pd.read_csv(csv).to_csv(path, index=False, na_rep='nan')
    curves = CurveSet(eph.t0, eph.P, t14, 0.25, 12, window_phase=0.15)
    curves.split(path)
    found = measure(read_curves(curves.paths), eph.t0, eph.P, *shape) if len(curves) else None
    return (found['snr'], found['depth']) if found else (0., np.nan)


if __name__ == '__main__':
    tables, work, wanted = sys.argv[1], os.path.abspath(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 20
    os.makedirs(os.path.join(work, 'firefly', 'data'), exist_ok=True)
    for f in glob.glob(os.path.join(os.path.abspath(tables), '*.csv.gz')):
        os.system(f'cp "{f}" "{work}/firefly/data/"')
    os.chdir(work)
    archive.catalog.load()
    nasa, now, rows = archive.catalog.nasa, ephemeris_source.today(), []
    for r in nasa.drop_duplicates('pl_name').itertuples():
        row = archive.catalog.exoclock_row(r.pl_name)
        n = ephemeris_source._nasa(r._asdict())
        if not row or n is None or not (n.t0_err > 0 and n.P_err > 0) or getattr(r, 'ttv_flag', 0) == 1:
            continue
        e = ephemeris_source._exoclock(row)
        if not ephemeris_source.stale(e, n, now):
            continue
        gap = (e.nearest(now)[0] - n.nearest(now)[0]) * 1440
        k, a = r.pl_radj * R_JUP / (r.st_rad * R_SUN), r.pl_orbsmax * AU / (r.st_rad * R_SUN)
        rows.append(dict(planet=r.pl_name, tic=r.tic_id, gap=gap, exo_err=ephemeris_source.measured_error(e, now), nasa_err=ephemeris_source.measured_error(n, now), k=k, a=a, inc=r.pl_orbincl, P=n.P, tmag=r.sy_tmag,
                         rank=k ** 2 / 10 ** (0.2 * (max(r.sy_tmag, 7) - 10)) / np.sqrt(n.P), e=e, n=n))
    d = pd.DataFrame(rows)
    print(f'{len(d)} planets without a TTV flag switch to NASA; {int((d.gap.abs() > 10).sum())} of them with the two over 10 min apart')
    d = d[(d.gap.abs() > 10) & d[['k', 'a', 'inc', 'tmag']].notna().all(axis=1)].sort_values('rank', ascending=False)
    done = []
    for r in d.itertuples():
        if len(done) == wanted:
            break
        shape = (r.k, r.a, r.inc)
        t14 = contacts(transit_shape(r.P, *shape))
        if not np.isfinite(t14):
            continue
        try:
            mission = TessMission(r.planet, os.path.join('firefly', r.planet), cache=True, tic_id=str(r.tic).replace('TIC ', ''))
            os.makedirs(mission.exo_folder, exist_ok=True)
            data = mission._search()
            csv = mission._save(mission._read(data['dataURL'][0]), data['obs_id'][0])
        except (SystemExit, Exception) as error:
            print(f'  {r.planet}: no curve ({type(error).__name__}: {str(error)[:80]})')
            continue
        (se, de), (sn, dn) = snr(csv, f'{r.planet}_e', r.e, t14, shape), snr(csv, f'{r.planet}_n', r.n, t14, shape)
        done.append((r.planet, r.gap, r.exo_err, r.nasa_err, t14, se, sn, dn))
        print(f'  {r.planet:14s} apart {r.gap:+8.1f} min, errors {r.exo_err:7.1f} and {r.nasa_err:5.1f}, T14 {t14:4.0f}; S/N at ExoClock {se:6.1f}, at NASA {sn:6.1f} (depth {dn:.2f})', flush=True)
    s = np.array([(x[5], x[6]) for x in done])
    seen = (s >= MIN_SNR).any(axis=1)
    print(f'{len(done)} planets; {int(seen.sum())} seen at either time (S/N {MIN_SNR}); NASA higher on {int((s[seen, 1] > s[seen, 0]).sum())} of them')
