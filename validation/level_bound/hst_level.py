"""
Does a bound on the level conflict with the WFC3 model, which has a level of its own (ADR 0062)?

    python -I hst_level.py <folder of reduced visits (csv)> ...

For each visit, chi-squared against the normalisation constant with everything else fitted (Eq. 29's five coefficients inside [-1, 1] as in a run, and Rp/R*), the orbit held at WASP-43 b's published shape. Nothing is sampled.
Where chi-squared is within 25 of its least value is where a fit can put the constant: a bound that leaves that region whole takes nothing away.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import batman  # noqa: E402
from firefly.analysis.ephemeris import transit_shape  # noqa: E402
from firefly.missions.hst_systematics import Wfc3Systematics, trim_visit  # noqa: E402

P, T0, A, INC, LD = 0.813475, 2456611.602825, 4.61, 81.293, (0.159, 0.303)          # the shape that hst_1213/e2e fitted
NORMS = np.r_[np.linspace(0.5, 0.94, 12), np.linspace(0.95, 1.05, 21), np.linspace(1.06, 1.5, 12)]


class Curve:
    def __init__(self, time, flux):
        self.times, self.flux = time, flux


def main(folders):
    for path in sorted(p for f in folders for p in glob.glob(os.path.join(f, 'iccz*.csv'))):
        d = pd.read_csv(path).dropna(subset=['Time', 'Flux', 'Flux_err']).sort_values('Time')
        model = Wfc3Systematics()
        x, _ = trim_visit(model, *(d[c].to_numpy(float) for c in ('Time', 'Flux', 'Flux_err', 'ScanDirection')), path)
        level = np.median(x['flux'])
        curve, error = Curve(x['time'], x['flux'] / level), x['error'] / level
        shape = transit_shape(P, 0.159, A, INC, LD)
        shape.t0 = T0 + round((np.median(x['time']) - T0) / P) * P
        transit = batman.TransitModel(shape, x['time'])

        def residuals(v, norm=None):
            *q, k, n = v if norm is None else (*v, norm)
            shape.rp = k
            return (model(curve, *q, 0, 0) * n - transit.light_curve(shape)) / (error * n)

        def best(norm=None, tail=()):
            low, high = [-1] * 5 + [0.05] + [0.5] * len(tail), [1] * 5 + [0.3] + [1.5] * len(tail)
            runs = [least_squares(residuals, [q0, 0, 0, q3, q4, 0.159, *tail], bounds=(low, high), x_scale=[.01, .1, .1, .3, .1, .01, *([.01] * len(tail))], args=(norm,)) for q0 in (0., .02) for q3 in (-.99, -.5) for q4 in (-.95, -.6, -.3)]
            return min(runs, key=lambda r: r.cost)
        free = best(tail=(1.,))
        chi2 = np.array([2 * best(n).cost for n in NORMS])
        near = NORMS[chi2 < 2 * free.cost + 25]
        print(f"{os.path.basename(path)}: {len(error)} exposures, least chi2 {2 * free.cost:.0f} at norm {free.x[-1]:.4f}, Rp/R* {free.x[5]:.4f}, q {np.round(free.x[:5], 3).tolist()}; "
              f"norms on the grid within 25 of it: {near.min() if len(near) else free.x[-1]:.3f} to {near.max() if len(near) else free.x[-1]:.3f}")
        print('    chi2 above the least at norm ' + ', '.join(f'{n:.2f}: {c - 2 * free.cost:.0f}' for n, c in zip(NORMS, chi2) if round(n * 100) in (50, 90, 94, 95, 97, 99, 100, 101, 103, 105, 106, 110, 150)))


if __name__ == '__main__':
    main([os.path.abspath(os.path.expanduser(a)) for a in sys.argv[1:]])
