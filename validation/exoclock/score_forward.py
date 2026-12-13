"""
Score ExoClock and NASA ephemerides on TESS transits from 2024 on, by the rules fixed in ADR 0025 before any scoring.

Reads timed_*.csv (from time_transits.py) and planet_shapes.csv. For each timed transit: the residual (measured minus
predicted) of each source and of the owner's per-planet rule and of the data ephemeris, in minutes and in units of its
stated error. Prints the decision rules of ADR 0025 with their numbers. Read-only.
"""
import glob
import numpy as np
import pandas as pd

rng = np.random.default_rng(0)
t = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('timed_*.csv'))], ignore_index=True)
sh = pd.read_csv('planet_shapes.csv').set_index('planet')
t = t[t['T'].notna()].copy()
print(len(t), 'timed transits of', t.planet.nunique(), 'planets in', t[['planet', 'sector']].drop_duplicates().shape[0], 'sectors')

def sig(t0e, Pe, t0, P, T):
    n = np.round((T - t0) / P)
    return np.hypot(t0e, n * Pe)

t['s_exo'] = [sig(sh.loc[p, 'exo_t0e'], sh.loc[p, 'exo_Pe'], sh.loc[p, 'exo_t0'], sh.loc[p, 'exo_P'], x) for p, x in zip(t.planet, t['T'])]
t['s_nasa'] = [sig(sh.loc[p, 'nasa_t0e'], sh.loc[p, 'nasa_Pe'], sh.loc[p, 'nasa_t0'], sh.loc[p, 'nasa_P'], x) for p, x in zip(t.planet, t['T'])]
t['ttv'] = t.planet.map(lambda p: sh.loc[p, 'ttv_flag'] == 1)
for src, col in (('exo', 'exo_pred'), ('nasa', 'nasa_pred')):
    t[f'd_{src}'] = (t['T'] - t[col]) * 1440                                  # minutes
    t[f'z_{src}'] = t[f'd_{src}'] / 1440 / np.hypot(t.err, t[f's_{src}'])      # in stated errors
t['disagree'] = (t.exo_pred - t.nasa_pred).abs() / np.hypot(t.s_exo, t.s_nasa) > 3

def rule(row, others):
    """The owner's rule: smaller predicted-time error; beyond 3 sigma apart, the source nearer the other transits' times."""
    if not np.isfinite(row.s_nasa):
        return 'exo'                                                             # decision 3: no NASA error
    choice = 'exo' if row.s_exo <= row.s_nasa else 'nasa'
    if row.disagree and len(others) >= 2:
        # rule 2 with a margin: the mean offset of the planet's other transits (other sectors if there are any)
        o = others
        me, mn = np.average(o.d_exo, weights=1 / o.err ** 2), np.average(o.d_nasa, weights=1 / o.err ** 2)
        se = 1 / np.sqrt(np.sum(1 / o.err ** 2)) * 1440
        if abs(abs(mn) - abs(me)) > 3 * se:
            choice = 'exo' if abs(me) < abs(mn) else 'nasa'
    return choice

pol = {'A_nasa': [], 'B_exo': [], 'C_rule': [], 'D_data': []}
for i, r in t.iterrows():
    pl = t[t.planet == r.planet]
    others = pl[pl.sector != r.sector] if (pl.sector != r.sector).any() else pl.drop(i)
    t.loc[i, 'choice'] = rule(r, others)
t['d_A'] = t.d_nasa
t['d_B'] = t.d_exo
t['d_C'] = np.where(t.choice == 'exo', t.d_exo, t.d_nasa)
# D: a straight line through the other sectors' timed transits (needs two other sectors)
d_data = []
for i, r in t.iterrows():
    o = t[(t.planet == r.planet) & (t.sector != r.sector)]
    if o.sector.nunique() >= 2 and len(o) >= 3:
        P = sh.loc[r.planet, 'exo_P']; n = np.round((o['T'] - r.exo_pred) / P)
        A = np.vstack([np.ones(len(o)), n]).T; w = 1 / o.err.values ** 2
        beta = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * o['T'].values))
        d_data.append((r['T'] - beta[0]) * 1440)
    else:
        d_data.append(np.nan)
t['d_D'] = d_data
t.to_csv('scored_transits.csv', index=False)

def per_planet(df, col):
    g = df.dropna(subset=[col]).groupby('planet')[col].apply(lambda x: np.mean(np.abs(x)))
    return g

def report(name, df):
    print(f'\n=== {name}: {df.planet.nunique()} planets, {len(df)} transits')
    out = {}
    for k in 'ABCD':
        g = per_planet(df, f'd_{k}')
        out[k] = g
        print(f'  policy {k}: planets {len(g):4d}  mean |residual| per planet {g.mean():8.2f} min  median {g.median():7.2f} min')
    for src in ('exo', 'nasa'):
        z = df[f'z_{src}'].dropna()
        if len(z):
            print(f'  {src:4}: residual / stated error: rms {np.sqrt(np.mean(z**2)):7.2f}  within 1/2/3 sigma: {(abs(z)<1).mean():.2f} {(abs(z)<2).mean():.2f} {(abs(z)<3).mean():.2f}')
    return out

main = t[~t.ttv]
res_all = report('all planets without the TTV flag', main)
dis = main[main.disagree]
res_dis = report('transits where the two sources disagree by more than 3 sigma', dis)
report('planets with the TTV flag (scored separately)', t[t.ttv])

# the decision rules of ADR 0025
print('\n=== decision rules of ADR 0025 (planets without the TTV flag)')
pa, pb, pc = (per_planet(dis, f'd_{k}') for k in 'ABC')
common = pa.index.intersection(pb.index)
wins_b = (pb.loc[common] < pa.loc[common]).mean() if len(common) else np.nan
rms_exo = np.sqrt(np.mean(main.z_exo.dropna() ** 2)); rms_nasa = np.sqrt(np.mean(main.z_nasa.dropna() ** 2))
print(f'rule 1: ExoClock closer on {wins_b:.0%} of {len(common)} disagreeing planets (needs >= 60%); rms of its z = {rms_exo:.2f} (needs <= 2); NASA rms z = {rms_nasa:.2f}')
best = 'B' if pb.mean() < pa.mean() else 'A'
pbest = pb if best == 'B' else pa
common = pc.index.intersection(pbest.index)
diff = (pc.loc[common] - pbest.loc[common]).values
boots = [rng.choice(diff, len(diff)).mean() for _ in range(2000)] if len(diff) else [np.nan]
print(f'rule 2: owner rule {pc.loc[common].mean():.2f} min vs best fixed policy ({best}) {pbest.loc[common].mean():.2f} min; difference {diff.mean() if len(diff) else float("nan"):+.2f} +- {np.std(boots):.2f} (bootstrap) -> kept only if it is smaller by more than the error')
print(f'coverage of the test: {main.planet.nunique()} planets, {len(main)} transits (ADR 0025 is wrong below 25 planets and 40 transits)')
