'''
ADR 0089: juliet on the injected transits of ADR 0050 and 0086. Run with the Python of an environment which has juliet, not Firefly's.

    python -I inject_juliet.py <first> <last> <step>        # injections first, first+step, ... below last; arms G and W; finished ones are skipped
'''
import glob
import io
import json
import os
import shutil
import sys
import time
import zipfile

import numpy as np
import pandas as pd

RUNS = os.path.expanduser('~/DEV/firefly-runs')
I, OUT = f'{RUNS}/inject_1221', f'{RUNS}/juliet_1231'
AU_RS = 215.032


def earlier(number):
    '''The folder of Firefly's fit of injection `number`.'''
    return f"{I}/{'default' if number < 96 else 'fresh'}/{number:04d}"


def injected(number):
    '''The truth, the limb darkening, Firefly's priors, the whole sector with the transit put in and the times of Firefly's windows.'''
    import batman
    truth = json.load(open(earlier(number) + '/truth.json'))
    u = json.load(open(f"{I}/store/{truth['star']}/star.json"))['u']
    with zipfile.ZipFile(glob.glob(glob.escape(earlier(number)) + '/firefly/folded/*.zip')[0]) as z:
        names = z.namelist()
        priors = pd.read_csv(io.BytesIO(z.read([n for n in names if n.endswith(' Priors.csv')][0]))).set_index('Parameter')
        windows = [pd.read_csv(io.BytesIO(z.read(n)))['Time'].values for n in names if '/split_curve_' in n and n.endswith('.csv')]
    table = pd.read_csv(f"{I}/store/{truth['star']}/{truth['sector']}").dropna(subset=['Time', 'Flux', 'Flux err'])
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = truth['t0'], truth['P'], truth['k'], truth['a'], truth['inc'], 0., 90., list(u), 'quadratic'
    t = table['Time'].values
    level = np.median(table['Flux'])
    flux = table['Flux'].values / level * batman.TransitModel(p, t).light_curve(p)
    return truth, priors, t, flux, table['Flux err'].values / level, windows


def flattened(truth, t, flux, err, windows):
    '''Arm W: the points of each window, divided by a quadratic fitted to those outside the transit.'''
    b, a = truth['b'], truth['a']
    half = truth['P'] / (2 * np.pi) * np.arcsin(np.sqrt((1 + truth['k']) ** 2 - b ** 2) / a)       # half the true duration
    kept = []
    for w in windows:
        m = (t >= w.min() - 1e-5) & (t <= w.max() + 1e-5)
        x = t[m] - t[m].mean()
        out = np.abs((t[m] - truth['t0'] + truth['P'] / 2) % truth['P'] - truth['P'] / 2) > 1.1 * half
        if out.sum() < 10:
            continue
        base = np.polyval(np.polyfit(x[out], flux[m][out], 2), x)
        kept.append((t[m], flux[m] / base, err[m] / base))
    return [np.concatenate(c) for c in zip(*kept)]


def fit(number, arm):
    '''One injection in one arm: <OUT>/<arm>/<number>/result.json.'''
    import juliet
    folder = f'{OUT}/{arm}/{number:04d}'
    if os.path.exists(folder + '/result.json'):
        return
    shutil.rmtree(folder, ignore_errors=True)
    truth, pr, t, flux, err, windows = injected(number)
    if arm == 'W':
        t, flux, err = flattened(truth, t, flux, err, windows)
    order = np.argsort(t)
    t, flux, err = t[order], flux[order], err[order]
    value = lambda name, col: float(pr.loc[name, col])
    # a is in AU in Firefly's priors; a/R* scales with it about the archive's value of the run
    archive = pd.read_csv(f'{I}/store/archives/nasa.csv.gz', low_memory=False)
    row = archive[archive.pl_name == truth['star']].iloc[0]
    ars = value('a', 'Input_A') * AU_RS / float(row.st_rad)
    width = ars * value('a', 'Input_B') / value('a', 'Input_A')
    priors = {'P_p1': ('normal', [value('P', 'Input_A'), value('P', 'Input_B')]), 't0_p1': ('normal', [value('t0', 'Input_A'), value('t0', 'Input_B')]),
              'p_p1': ('uniform', [value('rp', 'Input_A'), value('rp', 'Input_B')]), 'b_p1': ('uniform', [0., 1.]), 'a_p1': ('normal', [ars, width]),
              'q1_TESS': ('uniform', [0., 1.]), 'q2_TESS': ('uniform', [0., 1.]), 'ecc_p1': ('fixed', 0.), 'omega_p1': ('fixed', 90.),
              'mdilution_TESS': ('fixed', 1.), 'mflux_TESS': ('normal', [0., 0.1]), 'sigma_w_TESS': ('loguniform', [0.1, 1e4])}
    if arm == 'G':
        priors.update(GP_sigma_TESS=('loguniform', [1e-6, 1.]), GP_rho_TESS=('loguniform', [1e-3, 1e3]))
    priors = {k: {'distribution': d, 'hyperparameters': h} for k, (d, h) in priors.items()}
    extra = {'GP_regressors_lc': {'TESS': t}} if arm == 'G' else {}
    began = time.time()
    data = juliet.load(priors=priors, t_lc={'TESS': t}, y_lc={'TESS': flux}, yerr_lc={'TESS': err}, out_folder=folder, **extra)
    result = data.fit(sampler='dynesty', n_live_points=500, rstate=np.random.default_rng(number))
    s = result.posteriors['posterior_samples']
    out = {'number': number, 'arm': arm, 'star': truth['star'], 'points': len(t), 'minutes': (time.time() - began) / 60}
    for key, name in (('k', 'p_p1'), ('a', 'a_p1'), ('b', 'b_p1')):
        lo, mid, hi = np.percentile(s[name], [15.865, 50, 84.135])
        out.update({key: float(mid), key + '_err': float(hi - lo) / 2, 'true_' + key: truth[key]})
    json.dump(out, open(folder + '/result.tmp', 'w'))
    os.replace(folder + '/result.tmp', folder + '/result.json')


if __name__ == '__main__':
    first, last, step = (int(x) for x in sys.argv[1:4])
    for number in range(first, last, step):
        for arm in 'WG':
            try:
                fit(number, arm)
                print('done', number, arm, flush=True)
            except Exception:                   # one bad fit must not stop the queue; score.py counts what is missing
                import traceback
                traceback.print_exc()
