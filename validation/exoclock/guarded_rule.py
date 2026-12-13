"""
The guarded per-planet rule of ADR 0025 (the owner's choice, 2026-12-12) on the scored transits, and a simulation of ExoClock going stale.

Run in the folder holding scored_transits.csv (from score_forward.py). ExoClock is the default; NASA is chosen only when the two
sources disagree by more than 3 sigma (their stated errors inflated by the measured factors 2.05 and 5.17) AND the planet's
other transits favour NASA by more than 3 standard errors of their mean offset. Read-only.
"""
import numpy as np
import pandas as pd

KE, KN = 2.05, 5.17


def guard(d, stale=(), shift_min=0.0):
    """The choice per transit. `stale` planets have ExoClock's prediction moved by `shift_min` minutes (a simulation)."""
    d = d.copy()
    m = d.planet.isin(stale)
    d.loc[m, 'd_exo'] = d.loc[m, 'd_exo'] + shift_min
    d['exo_pred'] = np.where(m, d.exo_pred - shift_min / 1440, d.exo_pred)
    d['dis_cal'] = (d.exo_pred - d.nasa_pred).abs() / np.hypot(KE * d.s_exo, KN * d.s_nasa) > 3
    pick = []
    for i, r in d.iterrows():
        choice = 'exo'
        pl = d[d.planet == r.planet]
        others = pl[pl.sector != r.sector] if (pl.sector != r.sector).any() else pl.drop(i)
        if r.dis_cal and len(others) >= 2:
            w = 1 / others.err.values ** 2
            me, mn = np.average(others.d_exo, weights=w), np.average(others.d_nasa, weights=w)
            se = 1 / np.sqrt(w.sum()) * 1440
            if abs(mn) + 3 * se < abs(me):
                choice = 'nasa'
        pick.append(choice)
    d['pick'] = pick
    d['d_G'] = np.where(d.pick == 'exo', d.d_exo, d.d_nasa)
    return d


if __name__ == '__main__':
    t = pd.read_csv('scored_transits.csv')
    d = guard(t)
    print('transits where the guarded rule picks NASA on the data as they are:', int((d.pick == 'nasa').sum()), 'of', len(d))
    for name, df in (('no TTV flag, all', d[~d.ttv]), ('no TTV flag, disagreeing', d[(~d.ttv) & d.disagree]), ('TTV flag', d[d.ttv])):
        pp = lambda c: df.groupby('planet')[c].apply(lambda x: np.mean(np.abs(x)))
        print(f'{name:26} n={df.planet.nunique():3d}  NASA {pp("d_nasa").mean():7.2f}  ExoClock {pp("d_exo").mean():7.2f}  '
              f'old rule {pp("d_C").mean():7.2f}  guarded {pp("d_G").mean():7.2f} min')
    rng = np.random.default_rng(7)
    nt = t[~t.ttv]
    g = nt.groupby('planet').agg(n_sec=('sector', 'nunique'), nasa=('d_nasa', lambda x: np.mean(np.abs(x))))
    good = g[(g.nasa < 3) & (g.n_sec >= 2)].index.tolist()
    for shift in (15, 40, 120):
        stale = list(rng.choice(good, min(25, len(good)), replace=False))
        s = guard(nt, stale, shift)
        a, b = s[s.planet.isin(stale)], s[~s.planet.isin(stale)]
        f = lambda x: x.groupby('planet')[['d_exo', 'd_nasa', 'd_G']].agg(lambda y: np.mean(np.abs(y))).mean().round(2).to_dict()
        print(f'ExoClock stale by {shift} min on {len(stale)} planets: stale {f(a)} switched on {(a.pick == "nasa").mean():.0%}; '
              f'others {f(b)} false switches {(b.pick == "nasa").mean():.1%}')
