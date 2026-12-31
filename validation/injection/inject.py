"""
ADR 0050: put a transit of known shape into a star's real TESS light curve and run firefly() on it.

    python -I inject.py store  <store folder>                                  # the stars' light curves, taken out of saved runs
    python -I inject.py run    <code> <store> <out> <first> <last> [star]      # injections first..last-1, one after another
    python -I inject.py read   <out> [<out> ...]                               # the table of results

An injection is fixed by its number alone (star, sector, shape), so that two arms get the same ones.
"""
import csv
import glob
import json
import math
import os
import re
import shutil
import sys
import time
import zipfile

import numpy as np

SHIFT = float(os.environ.get('SHIFT', 0.3))        # of a period: where the transit goes, after the real one (the second set of ADR 0086 uses 0.7)
AU_RS = 215.032
# the grades of a verdict, and the words runs of 0.38 to 0.49 wrote for them
GRADES = ('no valid solution', 'questionable solution', 'no inconsistency found')
WORDS = dict(zip(('do not use', 'caution', 'no problem found'), GRADES))
RUNS = os.path.expanduser('~/DEV/firefly-runs')
# the star, a saved run that holds its curves, and the limb darkening TransitFit fitted there (read by `store`)
STARS = {'HD 3167 b': 'shallow_1219/HD_3167_b_a', '55 Cnc e': 'shallow_1219/55_Cnc_e_D5', 'KELT-11 b': 'arms_1221/KELT-11_b_E1', 'WASP-127 b': 'arms_1221/WASP-127_b_E1',
         'WASP-39 b': 'arms_1221/WASP-39_b_C', 'WASP-4 b': 'fold_1220/snapS', 'WASP-43 b': 'arms_1221/WASP-43_b_C', 'TrES-2 b': 'scoreboard/baseline_0221/TrES-2_b_1'}


def store(folder):
    '''Write <folder>/<star>/*.csv (each sector as Firefly downloaded it) and star.json (the limb darkening) for every star.'''
    for star, run in STARS.items():
        zips = sorted(glob.glob(f'{RUNS}/{run}/firefly/**/*.zip', recursive=True))
        out = os.path.join(folder, star)
        os.makedirs(out, exist_ok=True)
        with zipfile.ZipFile(zips[-1]) as z:
            curves = [n for n in z.namelist() if '/mastDownload/' in n and n.endswith('.csv') and 'split_curve' not in n]
            for n in curves:
                open(os.path.join(out, os.path.basename(n)), 'wb').write(z.read(n))
            table = csv.DictReader(z.read([n for n in z.namelist() if n.endswith('output_parameters/Complete_results.csv')][0]).decode().splitlines())
            u = {r['Parameter']: float(r['Best']) for r in table if r['Parameter'] in ('u0', 'u1')}
        json.dump({'u': [u['u0'], u['u1']], 'curves': len(curves)}, open(os.path.join(out, 'star.json'), 'w'))
        print(star, len(curves), 'sectors', u)


def shape(number, archive_k, archive_a):
    '''The injected Rp/R*, a/R*, b and inclination of injection `number`, about the archive's values.'''
    rng = np.random.default_rng(1000 + number)
    k = float(archive_k * rng.uniform(0.7, 1.3))
    a = float(archive_a * rng.normal(1, 0.045))
    b = float(rng.uniform(0, 0.9))
    return {'k': k, 'a': a, 'b': b, 'inc': math.degrees(math.acos(b / a))}


def transit(t, t0, P, truth, u):
    '''The light curve of the injected planet at the times `t`, 1 out of transit; the phase is kept in transit only on the near side of the star.'''
    import batman
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = t0, P, truth['k'], truth['a'], truth['inc'], 0., 90., list(u), 'quadratic'
    return batman.TransitModel(p, np.asarray(t, float)).light_curve(p)


def one(number, code, store_folder, out, stars=None, **settings):
    '''Injection `number`: run firefly() on it in <out>/<number> and write truth.json there. Returns nothing.'''
    import firefly
    import firefly.prior.archive as archive
    from firefly.missions.tess import TessMission
    import pandas as pd
    names = stars or list(STARS)
    star = names[number % len(names)]
    folder = os.path.join(out, f'{number:04d}')
    if os.path.exists(os.path.join(folder, 'done')):
        return
    shutil.rmtree(folder, ignore_errors=True)
    home = 'firefly_runs' if tuple(int(x) for x in firefly.__version__.split('.')[:2]) >= (0, 75) else 'firefly'      # ADR 0088; frozen snapshots of before
    os.makedirs(os.path.join(folder, home, 'data'))
    for f in glob.glob(os.path.join(store_folder, 'archives', '*')):
        shutil.copy(f, os.path.join(folder, home, 'data'))
    os.symlink(os.path.join(store_folder, 'ldtk'), os.path.join(folder, home, 'data', 'ldtk'))       # one cache of stellar spectra for all
    os.chdir(folder)
    facts = json.load(open(os.path.join(store_folder, star, 'star.json')))
    sectors = sorted(glob.glob(os.path.join(glob.escape(os.path.join(store_folder, star)), '*.csv')))
    sector = sectors[np.random.default_rng(5000 + number).integers(len(sectors))]
    truth = {}
    u = list(facts['u'])
    if os.environ.get('LD_OFFSET'):                 # ADR 0087: stars whose limb darkening is not the models', by the mean offset of Patel and Espinoza 2022 times 0 to 2
        off = float(np.random.default_rng(9000 + number).uniform(0, 2))
        u = [u[0] + 0.065 * off, u[1] - 0.107 * off]
        truth_ld = {'u': u, 'u_models': facts['u'], 'ld_offset': off}
    else:
        truth_ld = {'u': u}

    load = archive.ArchiveCatalog.load

    def shifted(self, *a, **k):
        result = load(self, *a, **k)
        rows = self.nasa.pl_name == star
        if not truth:
            r = self.nasa[rows].iloc[0]
            P, t0 = float(r.pl_orbper), float(r.pl_tranmid) + SHIFT * float(r.pl_orbper)
            from firefly.utils.constants import AU, R_JUP, R_SUN
            truth.update(shape(number, float(r.pl_radj) * R_JUP / (float(r.st_rad) * R_SUN), float(r.pl_orbsmax) * AU / (float(r.st_rad) * R_SUN)), P=P, t0=t0, star=star, shift=SHIFT, **truth_ld,
                         sector=os.path.basename(sector), number=number, settings={k: str(v) for k, v in settings.items()})
            if os.environ.get('DEPTH_ZERO'):
                truth['k'] = 1e-9
            self.nasa.loc[rows, 'pl_tranmid'] = t0
        return result

    def download(self):
        name = os.path.basename(sector)[:-4]
        here = os.path.join(self.exo_folder, 'mastDownload', name)
        os.makedirs(here, exist_ok=True)
        table = pd.read_csv(sector)
        table['Flux'] = table['Flux'] * transit(table['Time'], truth['t0'], truth['P'], truth, u)
        table.to_csv(os.path.join(here, name + '.csv'), index=False, na_rep='nan')
        return [os.path.join(here, name + '.csv')], [0]

    archive.ArchiveCatalog.load, TessMission.download = shifted, download
    archive.catalog.nasa = None
    began = time.time()
    try:
        firefly.firefly(star, ephemeris_source='nasa', nprocs=1, nlive=int(os.environ.get('NLIVE', 400)), **settings)
    finally:
        archive.ArchiveCatalog.load = load
        json.dump({**truth, 'minutes': (time.time() - began) / 60, 'version': firefly.__version__}, open('truth.json', 'w'), indent=1)
        open('done', 'w').write('')


def recovered(folder):
    '''One row: the truth and what the run's zip holds, or None if it is not finished.'''
    if not os.path.exists(os.path.join(folder, 'truth.json')):
        return None
    truth = json.load(open(os.path.join(folder, 'truth.json')))
    shape_of = ('k', 'a', 'b', 'inc')
    row = {**{k: v for k, v in truth.items() if k not in ('settings', *shape_of)}, **{f'true_{k}': truth[k] for k in shape_of}}
    zips = glob.glob(os.path.join(glob.escape(folder), 'firefly*', 'folded', '*.zip'))
    if not zips:
        return {**row, 'grade': 'no result'}
    with zipfile.ZipFile(zips[0]) as z:
        found = lambda end: [n for n in z.namelist() if n.endswith(end)]
        if not found('output_parameters/Complete_results.csv'):
            return {**row, 'grade': 'no result'}
        fit = {}
        for r in csv.DictReader(z.read(found('output_parameters/Complete_results.csv')[0]).decode().splitlines()):
            if r['Parameter'] in ('rp/r*', 'a/r*', 'inc', 't0', 'P'):
                fit.setdefault(r['Parameter'], (float(r['Best']), float(r['Error']) if re.match(r'[-\d.]+(e[-+]?\d+)?$', r['Error']) and r['Error'] != '-' else math.nan))
        verdict = json.loads(z.read(found('verdict.json')[0])) if found('verdict.json') else {}
    (k, dk), (a, da), (inc, di) = fit['rp/r*'], fit['a/r*'], fit['inc']
    i = math.radians(inc)
    b, db = abs(a * math.cos(i)), math.hypot(math.cos(i) * da, a * math.sin(i) * math.radians(di))
    return {**row, 'k': k, 'k_err': dk, 'a': a, 'a_err': da, 'b': b, 'b_err': db, 'inc': inc, 'inc_err': di, 'grade': WORDS.get(g := verdict.get('grade', 'none'), g),
            'reasons': ' '.join(verdict.get('reasons', [])), 'chi2': verdict.get('facts', {}).get('chi2'), 'beta': verdict.get('facts', {}).get('beta')}


def summary(rows):
    '''The numbers of the acceptance test for a list of `recovered` rows, as lines of text.'''
    import pandas as pd
    from scipy.stats import kstest, norm
    d = pd.DataFrame(rows)
    fitted = d[d.k.notna()].copy() if 'k' in d else d.iloc[:0]
    lines = [f'{len(d)} injections, {len(fitted)} fits; grades: ' + ', '.join(f'{g} {n}' for g, n in d.grade.value_counts().items())]
    if fitted.empty:
        return lines
    fitted['no_transit'] = fitted.b > 1 + fitted.k
    for p in 'kab':
        fitted[f'z_{p}'] = (fitted[p] - fitted[f'true_{p}']) / fitted[f'{p}_err']
    fitted['far'] = fitted[['z_k', 'z_a', 'z_b']].abs().max(axis=1) > 3
    good = fitted[(fitted.grade != GRADES[0])]
    for p, name in (('k', 'Rp/R*'), ('a', 'a/R*'), ('b', 'b')):
        z = good[f'z_{p}'].dropna()
        if len(z):
            off = (good[p] / good[f'true_{p}'] - 1).median() if p != 'b' else (good.b - good.true_b).median()
            lines.append(f'  {name:6s} n={len(z):3d}  |z|<1 {(z.abs() < 1).mean():.0%}  <2 {(z.abs() < 2).mean():.0%}  <3 {(z.abs() < 3).mean():.0%}  median z {z.median():+.2f}  '
                         f'median offset {off:+.2%}' .replace('offset', 'difference' if p == 'b' else 'offset') + f'  uniform p-values: KS p = {kstest(norm.cdf(z), "uniform").pvalue:.3f}')
    lines.append(f'  b within 0.2 of the truth: {((good.b - good.true_b).abs() < 0.2).mean():.0%}')
    lost, near, far = fitted[fitted.no_transit], fitted[~fitted.no_transit & ~fitted.far], fitted[~fitted.no_transit & fitted.far]
    for name, s in (('no transit found', lost), ('within 3 errors', near), ('over 3 errors off', far)):
        lines.append(f'  {name:18s} {len(s):3d}: ' + ', '.join(f'{g} {(s.grade == g).sum()}' for g in GRADES))
    for star, s in fitted.groupby('star'):
        lines.append(f'  {star:11s} {len(s):3d} fits, {int(s.no_transit.sum())} without a transit, median z of Rp/R* {s.z_k.median():+.2f}, median {s.minutes.median():.0f} min')
    return lines


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'store':
        store(sys.argv[2])
    elif what == 'run':
        code, store_folder, out, first, last = (os.path.abspath(os.path.expanduser(p)) if i < 3 else int(p) for i, p in enumerate(sys.argv[2:7]))
        sys.path.insert(0, code)
        import firefly
        assert firefly.__file__.startswith(code), firefly.__file__
        settings = json.loads(os.environ.get('SETTINGS', '{}'))
        for number in range(first, last, int(os.environ.get('STEP', 1))):
            one(number, code, store_folder, out, stars=sys.argv[7].split(',') if len(sys.argv) > 7 else None, **settings)
    elif what == 'read':
        import pandas as pd
        for out in sys.argv[2:]:
            rows = [r for f in sorted(glob.glob(os.path.join(os.path.expanduser(out), '[0-9]*'))) if (r := recovered(f))]
            print(out)
            print('\n'.join(summary(rows)) if rows else 'nothing finished')
            if rows:
                pd.DataFrame(rows).to_csv(os.path.join(os.path.expanduser(out), 'recovered.csv'), index=False)
