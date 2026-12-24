"""ADR 0074: a/R* from TIC v8 and Gaia FLAME against published values.    python -I compare.py <ps_host csv of ADR 0027> <csv of fetch.py>"""
import sys

import numpy as np
import pandas as pd

G, MSUN, RSUN, AU, DAY = 6.674e-11, 1.98847e30, 6.957e8, 1.495978707e11, 86400.0


def kepler(M, R, P):
    return (G * M * MSUN * (P * DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / (R * RSUN)


def targets(d):
    '''One row a planet: the median of the a/R* of papers other than the default one, not circular (ADR 0027), and A, the default row's.'''
    text = lambda s: s.astype(str).str.extract(r'>([^<]+)</a>')[0]  # noqa: E731
    d = d.assign(pl_ref=text(d.pl_refname), st_ref=text(d.st_refname), own=d.pl_orbsmax * AU / (d.st_rad * RSUN))
    default = d[d.default_flag == 1].drop_duplicates('pl_name').set_index('pl_name')
    default = default[(default.st_mass > 0) & (default.st_rad > 0) & (default.pl_orbper > 0) & (default.pl_orbsmax > 0)]
    t = d[d.pl_ratdor.notna() & (d.default_flag == 0) & d.pl_name.isin(default.index)]
    t = t[(t.pl_ref != t.pl_name.map(default.pl_ref)) & ~((t.own / t.pl_ratdor - 1).abs() < 0.003)]
    return default.assign(target=t.groupby('pl_name').pl_ratdor.median(), A=default.own).dropna(subset=['target'])


def report(name, t, key, rng):
    '''The criteria for the predictor in the column `key`.'''
    t = t.dropna(subset=[key])
    t = t[t[key] > 0].assign(both=lambda x: np.sqrt(x.A * x[key]))
    off = {k: (t[k] / t.target - 1).abs().to_numpy() for k in ('A', key, 'both')}
    picks = rng.integers(0, len(t), (3000, len(t)))
    print(f'\n{name}: {len(t)} planets')
    for k, label in (('A', "archive's default"), (key, name), ('both', 'mean of the two')):
        e = off[k]
        gain = np.median(off['A']) - np.median(e)
        err = np.std([np.median(off['A'][i]) - np.median(e[i]) for i in picks])
        print(f'  {label:20s} median {100 * np.median(e):5.1f}%  68% {100 * np.quantile(e, .68):5.1f}%  over 20% off {100 * (e > .2).mean():4.1f}%  ratio {np.median(t[k] / t.target):.3f}'
              + ('' if k == 'A' else f'  closer by {100 * gain:+.1f} +- {100 * err:.1f} points'))
    far = off['A'] > .2
    print(f'  archive over 20% off: {far.sum()} planets, of which within 10% here: {100 * (off[key][far] < .1).mean():.0f}%')


if __name__ == '__main__':
    t = targets(pd.read_csv(sys.argv[1], low_memory=False)).reset_index()
    s = pd.read_csv(sys.argv[2]).drop_duplicates('hostname')
    t = t.merge(s, on='hostname', how='left')
    t['T'], t['F'] = kepler(t.tic_mass, t.tic_rad, t.pl_orbper), kepler(t.mass_flame, t.radius_flame, t.pl_orbper)
    rng = np.random.default_rng(0)
    print(len(t), 'planets with a target')
    report('TIC v8', t[~t.st_ref.astype(str).str.contains('TICv8')], 'T', rng)
    report('Gaia FLAME', t, 'F', rng)
