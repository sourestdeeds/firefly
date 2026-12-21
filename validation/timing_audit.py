"""
Cross-instrument timing audit (docs/roadmap.md, action 1.2b).

Each curve is timed on its own with `firefly.analysis.ephemeris.fit_midtime`. For every instrument, a
straight line (weights 1/error^2) is fitted to the mid-times of all the OTHER instruments, and
that instrument's times are compared with it: the offset in seconds, its error (the curve's own
error and the line's at that epoch) and its size in sigma. A positive offset means the instrument's
transit is later than the other instruments' line says. No folded model and no full fit are used.

    python validation/timing_audit.py            (from anywhere; uses tests/fixtures only)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'tests'))
from firefly.analysis.ephemeris import fit_midtime, shape_from_priors          # noqa: E402

FIX = REPO / 'tests' / 'fixtures'


def curves_of(folder, pattern):
    for path in sorted((FIX / folder).glob(pattern)):
        d = pd.read_csv(path)
        err = [c for c in d.columns if c.lower().startswith('flux') and 'err' in c.lower()][0]
        yield path.name, d.Time.values, d.Flux.values, d[err].values


def priors(a_au, inc, rp_low, rp_high):
    return pd.DataFrame([['a', a_au, 0.], ['inc', inc, 0.], ['rp', rp_low, rp_high]],
                        columns=['Parameter', 'Input_A', 'Input_B'])


# the archive's values, as the pipeline's priors tables and consoles printed them (2026-12-07)
WASP39 = dict(name='WASP-39 b', t0=2455342.96913, P=4.0552941, t14=168., host_r=0.9,
              priors=priors(0.0486, 87.7, 0.0725, 0.2175))
HATP26 = dict(name='HAT-P-26 b', t0=2456901.0595, P=4.23452, t14=147.312, host_r=0.87,
              priors=priors(0.04748, 88.6, 0.0372072, 0.111622))


def instruments():
    """{planet: {instrument: [(name, time, flux, error)]}} from the fixtures."""
    w39 = {'TESS': list(curves_of('wasp39b_inputs', 'tess_e*.csv')),
           'NIRISS': list(curves_of('wasp39b_inputs', 'niriss_e*.csv'))}
    w39['NIRSpec G235H'] = [c for c in curves_of('wasp39b_jwst', '*.csv') if 'nirspec' in c[0]]
    hat = {'TESS': [], 'NIRISS': [], 'ground': []}
    for name, t, f, e in curves_of('hatp26b_all_missions', 't0_f*_e*.csv'):
        filt = int(name.split('_f')[1].split('_')[0])
        key = {0: 'TESS', 1: 'NIRISS'}.get(filt, 'ground' if filt < 8 else None)
        if key:
            hat[key].append((name, t, f, e))
    return {'WASP-39 b': (WASP39, w39), 'HAT-P-26 b': (HATP26, hat)}


def time_curves(planet, groups):
    shape = shape_from_priors(planet['priors'], planet['host_r'])
    rows = []
    for instrument, curves in groups.items():
        for name, t, f, e in curves:
            epoch = int(round((np.median(t) - planet['t0']) / planet['P']))
            fit = fit_midtime(t, f, e, planet['t0'] + epoch * planet['P'], planet['t14'],
                              planet['P'], *shape)
            if isinstance(fit, str):
                rows.append(dict(instrument=instrument, curve=name, epoch=epoch, time=np.nan,
                                 error=np.nan, note=fit))
            else:
                rows.append(dict(instrument=instrument, curve=name, epoch=epoch, time=fit.time,
                                 error=fit.error, note=''))
    return pd.DataFrame(rows)


def leave_one_instrument_out(times):
    """Offsets of each instrument from a line through the others (weights 1/error^2)."""
    good = times.dropna(subset=['time'])
    out = []
    for instrument in good.instrument.unique():
        mine, rest = good[good.instrument == instrument], good[good.instrument != instrument]
        if rest.epoch.nunique() < 2:
            out.append(dict(instrument=instrument, curves=len(mine), note='the others have fewer than 2 epochs'))
            continue
        ref = int(round(np.average(rest.epoch, weights=1 / rest.error ** 2)))
        x, y, w = rest.epoch.values - ref, rest.time.values, 1 / rest.error.values ** 2
        design = np.vstack([np.ones(len(x)), x]).T
        cov = np.linalg.inv(design.T @ (design * w[:, None]))
        beta = cov @ (design.T @ (w * y))
        chi2r = float(np.sum(w * (y - design @ beta) ** 2) / max(len(x) - 2, 1))
        scale = max(1., chi2r) ** 0.5
        for r in mine.itertuples():
            xe = r.epoch - ref
            pred = beta[0] + beta[1] * xe
            var = (cov[0, 0] + 2 * xe * cov[0, 1] + xe * xe * cov[1, 1]) * scale ** 2
            sigma = np.sqrt(r.error ** 2 + var)
            out.append(dict(instrument=instrument, curve=r.curve, epoch=r.epoch,
                            offset_s=(r.time - pred) * 86400, sigma_s=sigma * 86400,
                            z=(r.time - pred) / sigma, own_error_s=r.error * 86400,
                            line_error_s=np.sqrt(var) * 86400))
    return pd.DataFrame(out)


def main():
    pd.set_option('display.width', 200)
    for planet, (archive, groups) in instruments().items():
        times = time_curves(archive, groups)
        print(f'\n{planet}: {int(times.time.notna().sum())} of {len(times)} curves timed')
        result = leave_one_instrument_out(times)
        if 'offset_s' in result:
            print(result.dropna(subset=['offset_s']).round(1).to_string(index=False))
            by = result.dropna(subset=['offset_s']).groupby('instrument').apply(
                lambda g: pd.Series(dict(curves=len(g),
                                         weighted_offset_s=np.average(g.offset_s, weights=1 / g.sigma_s ** 2),
                                         error_s=1 / np.sqrt((1 / g.sigma_s ** 2).sum()))))
            by['z'] = by.weighted_offset_s / by.error_s
            print('\nper instrument (weighted):\n' + by.round(1).to_string())


if __name__ == '__main__':
    main()
