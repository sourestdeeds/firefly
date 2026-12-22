"""
ADR 0059: put planets of known shape into the public simulated PLATO light curves and run firefly() on them.

    python -I plato.py make <oxford folder> <store>             # choose the eight planets by the ADR's rule and write their curves (needs pyarrow)
    python -I plato.py run  <code> <store> <out> <arm A|B> <n>  # planet n (0 to 7) in one arm
    python -I plato.py read <store> <out>                       # the results against the truth
"""
import csv
import glob
import io
import json
import math
import os
import sys
import time
import zipfile

import numpy as np

DAY0 = 2461700.0             # the simulations count seconds from the start of observations
STAND_IN = 'KELT-11 b'       # the archive row that is replaced for the length of a run
BAND = [500, 1000]           # nm
LIMIT_B, BOUND_B = 0.01, 0.05


def transit(days, P, t0, k, a, inc, ld, n=24):
    '''The catalogue's transit averaged over the 600 s of each point.'''
    import batman
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = t0, P, k, a, inc, 0., 90., list(ld), 'nonlinear'
    return batman.TransitModel(p, np.asarray(days, float), supersample_factor=n + 1, exp_time=600 / 86400).light_curve(p)


def duration(P, k, a, b):
    return P / math.pi * math.asin(min(math.sqrt((1 + k) ** 2 - b ** 2) / (a * math.sin(math.acos(b / a))), 1))


def make(source, store):
    import pandas as pd
    stars, planets = (pd.read_feather(os.path.join(source, f)) for f in ('star_catalog.ftr', 'planet_catalog_inner.ftr'))
    z = zipfile.ZipFile(os.path.join(source, 'full-noplanet.zip'))
    read = lambda i: pd.read_feather(io.BytesIO(z.read(f'lightcurves/full_noplanet/cadence_600s/{i * 100:010d}.ftr')))
    span = 736.
    p = planets.assign(row=np.arange(len(planets)), n=(span - planets['T0']) / planets['Period'], t14=[duration(*v) for v in planets[['Period', 'Rp_Rstar', 'ap_Rstar', 'impact_parameter']].to_numpy()])
    p = p[(p.n >= 5) & (p.n <= 25) & (p.impact_parameter < 0.8)].copy()
    p['snr'] = [r.Rp_Rstar ** 2 / float(read(int(r.row)).flux_err.median()) * math.sqrt(r.n * r.t14 * 144) for r in p.itertuples()]
    p = p[p.snr > 20].sort_values('snr', ascending=False)
    chosen = p.iloc[np.linspace(0, len(p) - 1, 8).round().astype(int)]
    print(len(p), 'planets pass the rule')
    os.makedirs(store, exist_ok=True)
    for i, r in enumerate(chosen.itertuples()):
        d, s = read(int(r.row)), stars.iloc[int(r.row)]
        days = d.time.to_numpy() / 86400
        flux = d.flux.to_numpy() * transit(days, r.Period, r.T0, r.Rp_Rstar, r.ap_Rstar, r.inclination, (r.LD_a1, r.LD_a2, r.LD_a3, r.LD_a4))
        pd.DataFrame({'Time': days + DAY0, 'Flux': flux, 'Flux err': d.flux_err}).to_csv(os.path.join(store, f'{i}.csv'), index=False)
        rng = np.random.default_rng(100 + i)
        truth = dict(n=i, picid=int(r.PICid), P=r.Period, t0=r.T0 + DAY0, k=r.Rp_Rstar, a=r.ap_Rstar, b=r.impact_parameter, inc=r.inclination, t14=r.t14, transits=int(r.n) + 1, snr=r.snr, mag=float(s.PlatoMagNCAM),
                     teff=float(s.Teff), radius=float(s.Radius), mass=float(s.Mass), logg=float(s.logg),
                     prior=dict(a=r.ap_Rstar * (1 + 0.05 * rng.normal()), k=r.Rp_Rstar * (1 + 0.05 * rng.normal()), inc=min(r.inclination + 0.5 * rng.normal(), 90.),
                                t0=r.T0 + DAY0 + 0.002 * rng.normal(), P=r.Period + 0.002 / r.n * rng.normal()))
        json.dump(truth, open(os.path.join(store, f'{i}.json'), 'w'), indent=1)
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in truth.items() if k != 'prior'})


def run(code, store, out, arm, i):
    sys.path.insert(0, code)
    import shutil

    import firefly
    import firefly.archive as archive
    from firefly.retrieval import MultiRetrieval
    from firefly.utils.constants import AU, R_JUP, R_SUN
    assert firefly.__file__.startswith(code), firefly.__file__
    truth = json.load(open(os.path.join(store, f'{i}.json')))
    folder = os.path.join(out, f'{arm}{i}')
    os.makedirs(os.path.join(folder, 'firefly', 'data'), exist_ok=True)
    for f in glob.glob(os.path.join(store, 'archives', '*.csv.gz')):
        shutil.copy(f, os.path.join(folder, 'firefly', 'data'))
    os.chdir(folder)
    load, q = archive.ArchiveCatalog.load, truth['prior']

    def replaced(self, *args, **kwargs):
        result = load(self, *args, **kwargs)
        R = truth['radius'] * R_SUN
        values = dict(pl_orbper=q['P'], pl_orbpererr1=0.002 / truth['transits'], pl_tranmid=q['t0'], pl_tranmiderr1=0.002, pl_orbsmax=q['a'] * R / AU, pl_radj=q['k'] * R / R_JUP, pl_orbincl=q['inc'], pl_orbeccen=0., pl_trandur=truth['t14'] * 24,
                      st_rad=truth['radius'], st_mass=truth['mass'], st_teff=truth['teff'], st_logg=truth['logg'], st_met=0., st_meterr1=0.05)
        for name, value in values.items():
            self.nasa.loc[self.nasa.pl_name == STAND_IN, name] = value
        return result
    archive.ArchiveCatalog.load = replaced
    settings = {}
    if arm == 'B':
        settings['detrending_limits'] = [[-LIMIT_B, LIMIT_B]]
        options = MultiRetrieval.transitfit_options
        MultiRetrieval.transitfit_options = lambda self: {**options(self), 'normalise_limits': [1 - BOUND_B, 1 + BOUND_B]}
    began = time.time()
    firefly.firefly(STAND_IN, mission='external', ephemeris_source='nasa', nlive=int(os.environ.get('NLIVE', 400)), nprocs=int(os.environ.get('NPROCS', 4)),
                    external_curves=[dict(path=os.path.join(store, f'{i}.csv'), format='csv', time_system='BJD_TDB', filter=BAND, name='PLATO')], **settings)
    print(f'DRIVER DONE after {(time.time() - began) / 60:.1f} min', flush=True)


def read(store, out):
    rows = []
    for arm in 'AB':
        good = []
        for i in range(8):
            truth = json.load(open(os.path.join(store, f'{i}.json')))
            zips = glob.glob(f'{out}/{arm}{i}/firefly/*.zip')
            if not zips:
                print(f'{arm}{i}: no result')
                continue
            with zipfile.ZipFile(zips[-1]) as z:
                get = lambda end: z.read([n for n in z.namelist() if n.endswith(end)][0]).decode()
                fit = {r['Parameter']: (float(r['Best']), float(r['Error']) if r['Error'] not in ('-', '') else math.nan) for r in csv.DictReader(get('output_parameters/summary_output.csv').splitlines()) if r['Parameter'] in ('rp/r*', 'a/r*', 'inc')}
                verdict, before = json.loads(get('verdict.json')), json.loads(get('preflight.json'))
            (k, dk), (a, da), (inc, _) = fit['rp/r*'], fit['a/r*'], fit['inc']
            b = abs(a * math.cos(math.radians(inc)))
            wrong = verdict['facts'].get('wrong_level') or 0
            lost = b > 1 + k or wrong > 0
            log = open(f'{out}/{arm}{i}/log.txt').read() if os.path.exists(f'{out}/{arm}{i}/log.txt') else ''
            minutes = log.rsplit('DRIVER DONE after ', 1)[-1].split(' min')[0] if 'DRIVER DONE' in log else '?'
            good.append((lost, (k - truth['k']) / dk, k / truth['k'] - 1))
            print(f"{arm}{i}: {'LOST ' if lost else 'found'} S/N before {before[0]['snr'] if before else float('nan'):5.0f}, depth {before[0]['depth'] if before else float('nan'):.2f}; Rp/R* {k:.5f} +- {dk:.5f}, true {truth['k']:.5f} ({(k - truth['k']) / dk:+.1f} errors, {k / truth['k'] - 1:+.1%}); "
                  f"a/R* {a:.1f} +- {da:.1f}, true {truth['a']:.1f}; b {b:.2f}, true {truth['b']:.2f}; {wrong} curves at a wrong level; {verdict['grade']}; {minutes} min")
        if good:
            d = np.array(good, float)
            print(f'arm {arm}: {len(d)} fits, {int(d[:, 0].sum())} lost; Rp/R* within 3 errors {int((np.abs(d[:, 1]) < 3).sum())}, median distance {np.median(np.abs(d[:, 2])):.1%}\n')


if __name__ == '__main__':
    what, *rest = sys.argv[1:]
    rest = [os.path.abspath(os.path.expanduser(r)) if '/' in r else r for r in rest]
    {'make': make, 'run': lambda c, s, o, arm, i: run(c, s, o, arm, int(i)), 'read': read}[what](*rest)
