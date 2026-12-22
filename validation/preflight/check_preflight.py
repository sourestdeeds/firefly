"""
ADR 0054, criteria 1, 2, 3 and 5: is the transit in the data? Offline, on real TESS curves.

    python -I check_preflight.py <dry run folder> <injection store> [<number of injections>]

1: the cut curves a default fit of each scoreboard planet would be given (dry_run.py's output). 2 and 3: the sectors of the injection stars (validation/injection), cut
0.3 of a period after the real transit, as they are and with the transit of each injection put in.
"""
import glob
import os
import shutil
import sys
import tempfile
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'injection'))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import inject  # noqa: E402

from firefly.analysis.ephemeris import shape_from_priors, transit_shape  # noqa: E402
from firefly.analysis.preflight import MIN_SNR, contacts, judge, measure, read_curves  # noqa: E402
from firefly.curves import CurveSet  # noqa: E402
from firefly.utils.constants import AU, R_JUP, R_SUN  # noqa: E402


def real(folder, nasa):
    '''Criterion 1 (and 5, the time): one line for each planet.'''
    rows = []
    for run in sorted(glob.glob(os.path.join(folder, '*', 'firefly', '* Priors.csv')) + glob.glob(os.path.join(folder, '*', 'firefly', '*', '* Priors.csv'))):
        planet = os.path.basename(run)[:-len(' Priors.csv')]
        priors = pd.read_csv(run)
        value = priors.set_index('Parameter')['Input_A'].astype(float)
        shape = shape_from_priors(priors, float(nasa.loc[planet, 'st_rad']))
        paths = sorted(glob.glob(os.path.join(glob.escape(os.path.dirname(run)), 'mastDownload', '**', 'split_curve_*.csv'), recursive=True))
        began = time.time()
        found = measure(read_curves(paths), value['t0'], value['P'], *shape)
        took = time.time() - began
        if found is None:
            rows.append((planet, 0., False))
            print(f'  {planet:12s} {len(paths)} curves: NOT MEASURED')
            continue
        words = judge(found, 0.25, 2.25)
        rows.append((planet, found['snr'], not words))
        print(f"  {planet:12s} depth {found['depth']:.3f} +- {found['error']:.3f} of {found['expected'] * 1e6:6.0f} ppm, S/N {found['snr']:6.1f}, {found['curves']}/{len(paths)} curves, {took:.1f} s {words}")
    return rows


def cut(sector, t0, P, t14, transit=None):
    '''The epochs of one sector's csv, cut as a run cuts them, as arrays. `transit` is a function of the time to multiply the flux by.'''
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'curve.csv')
        if transit is None:
            shutil.copy(sector, path)
        else:
            table = pd.read_csv(sector)
            table['Flux'] = table['Flux'] * transit(table['Time'])
            table.to_csv(path, index=False, na_rep='nan')
        curves = CurveSet(t0, P, t14, 0.25, 12, window_phase=0.15)
        curves.split(path)
        return read_curves(curves.paths)


def star_facts(star, nasa):
    '''P, t0 shifted by 0.3 of a period, and the archive's Rp/R*, a/R* and inclination.'''
    r = nasa.loc[star]
    rstar = float(r.st_rad) * R_SUN
    P = float(r.pl_orbper)
    return P, float(r.pl_tranmid) + inject.SHIFT * P, float(r.pl_radj) * R_JUP / rstar, float(r.pl_orbsmax) * AU / rstar, float(r.pl_orbincl)


if __name__ == '__main__':
    folder, store = (os.path.expanduser(p) for p in sys.argv[1:3])
    number = int(sys.argv[3]) if len(sys.argv) > 3 else 96
    nasa = pd.read_csv(os.path.join(store, 'archives', 'nasa.csv.gz'), low_memory=False).drop_duplicates('pl_name').set_index('pl_name')
    print('1. Real transits')
    rows = real(folder, nasa)
    print(f'   {sum(s >= MIN_SNR for _, s, _ in rows)} of {len(rows)} at S/N {MIN_SNR} or more, {sum(ok for *_, ok in rows)} without a warning')

    print('2. No transit there')
    snrs = []
    for star in inject.STARS:
        P, t0, k, a, inc = star_facts(star, nasa)
        t14 = contacts(transit_shape(P, k, a, inc))
        for sector in sorted(glob.glob(os.path.join(glob.escape(os.path.join(store, star)), '*.csv'))):
            found = measure(cut(sector, t0, P, t14), t0, P, k, a, inc)
            if found is not None:
                snrs.append((star, found['snr'], found['depth'], found['error']))
    s = np.array([x[1] for x in snrs])
    for star in inject.STARS:
        mine = [x for x in snrs if x[0] == star]
        print(f'  {star:12s} {len(mine):2d} sectors, S/N ' + ' '.join(f'{x[1]:+.1f}' for x in mine))
    print(f'   {len(s)} trials: {np.mean(s >= MIN_SNR):.1%} at S/N {MIN_SNR} or more, {np.mean(np.abs(s) < 3):.1%} with |S/N| under 3, spread of S/N {np.std(s):.2f}')

    print('3. Transits of known depth')
    out = []
    for n in range(number):
        star = list(inject.STARS)[n % len(inject.STARS)]
        P, t0, k, a, inc = star_facts(star, nasa)
        sectors = sorted(glob.glob(os.path.join(glob.escape(os.path.join(store, star)), '*.csv')))
        sector = sectors[np.random.default_rng(5000 + n).integers(len(sectors))]
        truth = inject.shape(n, k, a)
        u = pd.read_json(os.path.join(store, star, 'star.json'), typ='series')['u']
        t14 = contacts(transit_shape(P, k, a, inc))
        found = measure(cut(sector, t0, P, t14, lambda t: inject.transit(t, t0, P, truth, u)), t0, P, k, a, inc)
        true = (1 - inject.transit([t0], t0, P, truth, u)[0]) / found['expected']
        out.append(dict(n=n, star=star, b=truth['b'], true=true, depth=found['depth'], error=found['error'], snr=found['snr']))
    d = pd.DataFrame(out)
    d['z'], d['off'] = (d.depth - d.true) / d.error, d.depth / d.true - 1
    d['ok'] = (d.z.abs() < 3) | (d.off.abs() < 0.15)
    clear = d[d.true / d.error > 10]
    print(d.groupby('star')[['off', 'snr']].median().round(3).to_string())
    print(f'   {len(d)} injections: {d.ok.mean():.1%} within 3 errors or 15%; median offset {d.off.median():+.1%}; of the {len(clear)} over 10 errors deep {np.mean(clear.snr >= MIN_SNR):.1%} are found')
    print(d[~d.ok].round(3).to_string(index=False))
