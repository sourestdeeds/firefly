"""
How reliable are the thresholds of the data ephemeris (ADR 0015)? Monte Carlo on synthetic curves, with
no TransitFit (roadmap 0.5, tier A). Run:  nice -n 15 python validation/estimator_montecarlo.py [N]

ACCEPTANCE (written before the first run, 2026-12-07)
  1. Detection. Curves with no transit are accepted as transits (MIN_DETECTION = 25) in at most 1% of draws, for every
     noise level tried, and a transit of signal to noise at least 15 is accepted in at least 95% of draws.
  2. Time and its error. With white noise and the true shape, (fitted - true) / error has a mean within 0.2 of zero
     and a root mean square between 0.8 and 1.25, and 68% +- 8% of draws lie within one error. With red noise or a
     shape that is wrong by 20% in depth and a/R*, the mean stays within 0.5 and the rms below 1.6 (these are the cases
     the error scaling is meant to cover).
  3. Period. With the archive's period right, wrong by 1, 3 and 10 sigma: the share of draws in which the data period is
     within 3 combined sigma of the truth is at least 95%; the disagreement warning (gap over 3 combined sigma, as in
     Retrieval.use_measured_ephemeris) fires in at most 2% of draws when the archive is right and in at least 90% when
     it is wrong by 10 sigma; and a prior centred on the data with 5 times its error contains the true period in at
     least 98% of draws.
A result that does not meet these is reported as it is and the thresholds are not re-tuned to pass.
"""
import sys
from pathlib import Path

import batman
import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from firefly.analysis.ephemeris import (GENERIC_LD, MIN_DETECTION, data_ephemeris, fit_midtime,      # noqa: E402
                               transit_shape)

P_TRUE, A_TRUE, INC_TRUE, RP_TRUE, T14 = 4.2345, 12.0, 88.0, 0.0737, 147.
TRUE_LD = (0.30, 0.30)          # the template assumes GENERIC_LD: a deliberate mismatch
SIGMA_ARCHIVE = 1.5e-5          # the archive period error of HAT-P-26 b


def curve(rng, centre, sigma, points=400, half_window=0.25, rp=RP_TRUE, a=A_TRUE, inc=INC_TRUE, ld=TRUE_LD,
          red=0., baseline=0.002):
    """A transit at `centre` (days from the origin t = 0) with white noise sigma and optional red noise: an AR(1)
    process with the same variance (correlation `red` between neighbours) added to the white."""
    t = centre + np.linspace(-half_window, half_window, points)
    shape = transit_shape(P_TRUE, rp, a, inc, ld)
    shape.t0 = centre
    flux = batman.TransitModel(shape, t).light_curve(shape) * (1 + baseline * (t - centre))
    noise = rng.normal(0, sigma, points)
    if red > 0:
        slow = np.zeros(points)
        slow[0] = rng.normal()
        for i in range(1, points):
            slow[i] = red * slow[i - 1] + np.sqrt(1 - red ** 2) * rng.normal()
        noise = np.sqrt(1 - 0.5) * noise + sigma * np.sqrt(0.5) * 1.0 * slow
    return t, flux + noise, np.full(points, sigma)


def detection(rng, n):
    """The template has the archive's depth, so signal to noise is set by the noise at that depth."""
    print('\n1. Detection (accepted as a transit, share of draws; the depth is the template depth)')
    n_in = 400 * (T14 / 1440) / 0.5                      # points in transit
    depth = RP_TRUE ** 2 * 1.06                          # about, with limb darkening
    snrs = (0, 3, 5, 10, 15, 30)
    print('   ' + f"{'SNR':>6} {'sigma':>9} {'accepted':>10}")
    for snr in snrs:
        sigma = 4e-3 if snr == 0 else depth * np.sqrt(n_in) / snr
        ok = 0
        for _ in range(n):
            t, f, e = curve(rng, 0., sigma, rp=1e-7 if snr == 0 else RP_TRUE)
            fit = fit_midtime(t, f, e, 0., T14, P_TRUE, RP_TRUE, A_TRUE, INC_TRUE)
            ok += not isinstance(fit, str)
        print(f'   {snr:6d} {sigma:9.1e} {ok / n:10.3f}')


def time_calibration(rng, n):
    print('\n2. Mid-time and its error ((fitted - true) / error; share within one error)')
    cases = [('white noise, true shape', dict()), ('red noise (0.9)', dict(red=0.9)),
             ('shape wrong: depth and a/R* 20% off', dict(shape_error=True))]
    for sigma in (6e-4, 1.7e-3, 4e-3):
        for name, options in cases:
            z, size = [], []
            for _ in range(n):
                t, f, e = curve(rng, 0., sigma, red=options.get('red', 0.))
                shape = (RP_TRUE, A_TRUE, INC_TRUE)
                if options.get('shape_error'):
                    shape = (RP_TRUE * 0.9, A_TRUE * 0.8, INC_TRUE)
                fit = fit_midtime(t, f, e, rng.uniform(-0.01, 0.01), T14, P_TRUE, *shape)
                if isinstance(fit, str):
                    continue
                z.append(fit.time / fit.error)
                size.append(fit.error * 86400)
            z = np.array(z)
            print(f'   sigma {sigma:.1e}, {name:<38} n {len(z):4d}  mean z {z.mean():+.2f}  rms {np.sqrt((z ** 2).mean()):.2f}  '
                  f'within 1: {np.mean(np.abs(z) < 1):.2f}  median error {np.median(size):.0f} s')


def period(rng, n):
    print('\n3. Period from 8 curves at epochs 0-2, 150-152 and 400-401 (sigma_archive 1.5e-5)')
    epochs = [0, 1, 2, 150, 151, 152, 400, 401]
    print(f"   {'archive off by':>16} {'ok':>6} {'within 3 sigma':>16} {'warned':>8} {'5x prior holds truth':>22} {'median P error':>16}")
    for k in (0, 1, 3, 10):
        ok = within = warned = contains = 0
        errors = []
        for _ in range(n):
            sigma = 1.7e-3
            data = []
            for e in epochs:
                t, f, err = curve(rng, e * P_TRUE, sigma)
                data.append((f'c{e}', t, f, err, True))
            shift = k * SIGMA_ARCHIVE * rng.choice([-1, 1])
            result = data_ephemeris(data, 0.0, P_TRUE + shift, T14, RP_TRUE, A_TRUE, INC_TRUE)
            if not result.ok:
                continue
            ok += 1
            f_ = result.fit
            comb = np.hypot(f_.P_error, SIGMA_ARCHIVE)
            within += abs(f_.P - P_TRUE) < 3 * comb
            warned += abs(f_.P - (P_TRUE + shift)) > 3 * comb
            contains += abs(f_.P - P_TRUE) < 5 * f_.P_error
            errors.append(f_.P_error)
        print(f'   {k:>10} sigma {ok / n:6.2f} {within / max(ok, 1):16.3f} {warned / max(ok, 1):8.3f} '
              f'{contains / max(ok, 1):22.3f} {np.median(errors):16.2e}')


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = np.random.default_rng(2026)
    print(f'MIN_DETECTION = {MIN_DETECTION}; generic LD {GENERIC_LD}, true LD {TRUE_LD}; N = {n} per cell')
    detection(rng, n)
    time_calibration(rng, n)
    period(rng, max(n // 4, 20))
