"""
ADR 0060, criteria 1, 2, 3 and 5: is a transit found when its time is not known, and only then? Offline, on real TESS sectors.

    python -I check_find.py <injection store> <exoclock.csv.gz> [<number of injections>]
"""
import glob
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'injection'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import inject  # noqa: E402
from check_preflight import star_facts  # noqa: E402

from firefly.analysis.ephemeris import transit_shape  # noqa: E402
from firefly.analysis.find import look  # noqa: E402
from firefly.analysis.preflight import contacts  # noqa: E402


def sector(path, transit=None):
    d = pd.read_csv(path)
    flux = d['Flux'].to_numpy(float)
    return d['Time'].to_numpy(float), flux if transit is None else flux * transit(d['Time']), d.iloc[:, 2].to_numpy(float)


if __name__ == '__main__':
    store, exo = (os.path.expanduser(p) for p in sys.argv[1:3])
    number = int(sys.argv[3]) if len(sys.argv) > 3 else 96
    nasa = pd.read_csv(os.path.join(store, 'archives', 'nasa.csv.gz'), low_memory=False).drop_duplicates('pl_name').set_index('pl_name')
    sectors = lambda star: sorted(glob.glob(os.path.join(glob.escape(os.path.join(store, star)), '*.csv')))
    print('1. No transit there (0.3 of a period from the real one, 0.15 either side)')
    wrong, trials, highest = [], 0, []
    for star in inject.STARS:
        P, t0, k, a, inc = star_facts(star, nasa)
        for path in sectors(star):
            f = look([sector(path)], t0, P, 1e9, k, a, inc, .25, 2.25, reach=0.15 * P * 1440 - contacts(transit_shape(P, k, a, inc)) / 2)
            trials += 1
            highest.append(f.snr)
            if f.accepted:
                wrong.append((star, os.path.basename(path)[:24], round(f.offset, 1), round(f.snr, 1), round(f.depth, 2)))
    print(f'   {len(wrong)} of {trials} accepted: {wrong}; highest S/N {np.sort(highest)[-5:].round(1)}')

    print('2. Known transits, predicted wrongly by up to 0.15 of a period')
    rows = []
    for n in range(number):
        star = list(inject.STARS)[n % len(inject.STARS)]
        P, t0, k, a, inc = star_facts(star, nasa)
        path = sectors(star)[np.random.default_rng(5000 + n).integers(len(sectors(star)))]
        truth = inject.shape(n, k, a)
        u = json.load(open(os.path.join(store, star, 'star.json')))['u']
        t14 = contacts(transit_shape(P, k, a, inc))
        wrong_by = float(np.random.default_rng(9000 + n).uniform(-1, 1) * (0.15 * P * 1440 - t14 / 2))
        light = sector(path, lambda t: inject.transit(t, t0, P, truth, u))
        f = look([light], t0 + wrong_by / 1440, P, 1e9, k, a, inc, .25, 2.25, reach=abs(wrong_by) + 0.1 * t14)          # as far as the injected one: further on one side is the star's own planet
        at_truth = look([light], t0, P, 1e9, k, a, inc, reach=0.).before
        rows.append(dict(n=n, star=star, b=truth['b'], wrong_by=wrong_by, miss=(f.offset + wrong_by) / t14, error=f.error / t14, snr=f.snr, truth=at_truth, accepted=f.accepted))
    d = pd.DataFrame(rows)
    d['found'] = d.accepted & (d.miss.abs() < 0.25)
    clear = d[d.truth > 10]
    print(f'   {len(d)} injections, {len(clear)} with S/N over 10 at the true time: {clear.found.mean():.1%} found within a quarter of the duration; median miss {clear.miss.abs().median():.3f} durations; miss over its error {np.median(np.abs(clear.miss / clear.error)):.2f}')
    print(d[(d.truth > 10) & ~d.found].round(2).to_string(index=False))

    print('3. HD 3167 b from ExoClock\'s ephemeris')
    e = pd.read_csv(os.path.expanduser(exo))
    row = e[e.pl_name.str.replace(' ', '') == 'HD3167b'].iloc[0]
    _, _, k, a, inc = star_facts('HD 3167 b', nasa)
    light = [sector(p) for p in sectors('HD 3167 b')]
    middle = float(np.nanmedian(light[0][0]))
    error = 2.05 * np.hypot(row.t0_err, (middle - row.t0) / row.P * row.P_err) * 1440
    began = time.time()
    print('  ', look(light, row.t0, row.P, error, k, a, inc, .25, 2.25), f'{time.time() - began:.1f} s')

    print('5. The time for ten sectors (TrES-2 b, 0.15 of a period either side)')
    P, t0, k, a, inc = star_facts('TrES-2 b', nasa)
    began = time.time()
    look([sector(p) for p in sectors('TrES-2 b')], t0, P, 1e9, k, a, inc, reach=0.15 * P * 1440)
    print(f'   {len(sectors("TrES-2 b"))} sectors: {time.time() - began:.1f} s')
