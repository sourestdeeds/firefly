"""
Acceptance test S of ADR 0067: velocities() against Table 8 of Bonomo et al. 2017 (arXiv:1704.00373; values read from the PDF's text into bonomo_2017_table8.csv).

    python -I score.py <run folder> [planet ...]            one run each of every planet with the flag E or C that the development did not use, then the criteria

Run folder: where downloads and results go. Without planets a finished one is read again and not run.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# the 16 planets that ADR 0064 and the development of the rule had looked at
USED = ['HAT-P-2 b', 'WASP-18 b', 'WASP-43 b', 'HD 3167 b', 'HD 17156 b', 'HD 80606 b', 'HD 189733 b', 'HD 209458 b', 'HD 149026 b', 'WASP-4 b', 'WASP-6 b', 'WASP-8 b', 'WASP-16 b', 'WASP-19 b', 'WASP-41 b', 'WASP-80 b']


def main(folder, planets):
    sys.path.insert(0, os.path.join(HERE, '..', '..'))
    os.makedirs(folder, exist_ok=True)
    os.chdir(folder)
    from firefly import velocities
    from firefly.prior import archive
    table = pd.read_csv(os.path.join(HERE, 'bonomo_2017_table8.csv'))
    table = table[table['flag'].isin(['E', 'C']) & ~table['planet'].isin(USED)]
    archive.catalog.load()
    names = set(archive.catalog.nasa['pl_name'])
    rows = []
    for _, theirs in table.iterrows():
        planet = theirs['planet']
        if planets and planet not in planets:
            continue
        if planet not in names:
            print(f'{planet}: not under this name in the archive')
            continue
        path = os.path.join('firefly', 'velocities', planet, 'result.json')
        if not os.path.exists(path):
            print(f'=== {planet}', flush=True)
            if velocities(planet) is None:
                continue
        with open(path) as f:
            ours = json.load(f)
        apart = lambda name, a, b: abs(a - b) / np.hypot(ours[name][1], theirs[f'{name}_err'])
        rows.append(dict(planet=planet, flag=theirs['flag'], orbit=ours['orbit'], n=ours['velocities'], nights=ours['nights'], e=ours['e'][0], e_err=ours['e'][1], limit=ours['e_limit'], ln_bayes=ours['conditions']['ln_bayes'],
                         K=ours['K'][0], K_err=ours['K'][1], K_theirs=theirs['K'], K_apart=apart('K', ours['K'][0], theirs['K']),
                         e_apart=apart('e', ours['e'][0], theirs['e']), w_apart=apart('w', (ours['w'][0] - theirs['w'] + 180) % 360 - 180, 0)))
    r = pd.DataFrame(rows).round(3)
    print(r.to_string(index=False))
    judged = r[r['orbit'] != 'not judged']
    E, C = judged[judged['flag'] == 'E'], judged[judged['flag'] == 'C']
    both = E[E['orbit'] == 'eccentric']
    wrong = C[C['orbit'] == 'eccentric']['planet'].tolist()
    met = lambda ok: 'met' if ok else 'NOT MET'
    print(f'S1 {met(not wrong)}: C called eccentric: {wrong or "none"} of {len(C)}')
    print(f"S2 {met(len(E) and len(both) >= 0.8 * len(E) and not (E['orbit'] == 'circular').any())}: E called {E['orbit'].value_counts().to_dict()}")
    close = judged['K_apart'] <= 3
    print(f"S3 {met((both[['e_apart', 'w_apart']] <= 3).all(axis=None) and close.mean() >= 0.9)}: largest e {both['e_apart'].max()}, w {both['w_apart'].max()} combined errors; K within 3 for {close.sum()} of {len(judged)}")
    print(f'S4 {met(len(judged) >= 12 and len(E) >= 3)}: {len(judged)} judged, {len(E)} with the flag E')


if __name__ == '__main__':
    main(os.path.abspath(sys.argv[1]), sys.argv[2:])
