"""ADR 0066, V2: python -I round_trip.py <code folder>. Noiseless eccentric transits (b 0.3) fitted with a circle and converted: how far a/R*, Rp/R* and b are from what was put in."""
import math
import sys

import batman
import numpy as np
from scipy.optimize import least_squares

if __name__ == '__main__':
    sys.path.insert(0, sys.argv[1])
    from firefly.utils.geometry import circular_twin, eccentric_twin, impact_parameter
    for name, P, k, a, e, w in (('HAT-P-2 b', 5.6335, 0.0723, 8.99, 0.5172, 188.01), ('HD 17156 b', 21.2164, 0.0745, 23.19, 0.6772, 122.06), ('HD 118203 b', 6.135, 0.0554, 7.24, 0.3136, 155.5), ('K2-25 b', 3.4846, 0.1078, 21.1, 0.428, 120.)):
        for b in (0.05, 0.3, 0.6):
            s = batman.TransitParams()
            s.t0, s.per, s.rp, s.a, s.ecc, s.w, s.u, s.limb_dark = 0., P, k, a, e, w, [0.3, 0.2], 'quadratic'
            s.inc = inc = math.degrees(math.acos(b / impact_parameter(a, 0., e, w)))
            t = np.linspace(-0.25, 0.25, 4001)
            truth = batman.TransitModel(s, t, max_err=0.1).light_curve(s)
            s.ecc, s.w = 0., 90.
            start = circular_twin(a, inc, e, w)[0]

            def off(x):
                s.a, s.rp, s.inc = x[0] * start, x[2] * k, math.degrees(math.acos(min(abs(x[1]) / (x[0] * start), 1.)))
                return (batman.TransitModel(s, t - x[3] / 100, max_err=0.1).light_curve(s) - truth) * 1e6
            best = min((least_squares(off, [1.05, at, 1., 0.], diff_step=1e-4, x_scale=[0.05, 0.1, 0.01, 0.01]) for at in (0.1, 0.35, 0.6)), key=lambda r: r.cost)
            left = np.abs(off(best.x)).max()
            back = eccentric_twin(s.a, s.inc, e, w)
            print(f'{name:12} b {b:.2f}: a/R* {back[0] / a - 1:+.2%}, Rp/R* {s.rp / k - 1:+.3%}, b {abs(impact_parameter(*back, e, w)):.3f}, mid-time {best.x[3] * 864:+.0f} s, largest misfit {left:.1f} ppm')
