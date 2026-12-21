"""ADR 0053: the acceptance test on Ivshina and Winn's table 4 (CC-BY, Zenodo 5904270). python -I check_period_change.py table4.csv"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from firefly.analysis.period_change import CHANGING, CONSTANT, POSSIBLE, period_change  # noqa: E402


def read(path):
    '''{system: (epochs, times, errors)} without the rows that are not one transit each or give no error.'''
    rows = defaultdict(list)
    for r in csv.DictReader(open(path, encoding='utf-8')):
        try:
            e, t, s = int(r['Orbit number']), float(r['T_mid']), float(r['Uncertainty (days)'])
        except ValueError:
            continue
        if r['#'].strip() == '1' and s > 0:
            rows[r['System']].append((e, t, s))
    return {k: tuple(np.array(v).T) for k, v in rows.items()}


if __name__ == '__main__':
    table = read(sys.argv[1])
    big = {k: v for k, v in table.items() if len(v[0]) >= 10 and len(set(v[0])) >= 5}
    print(f'{sum(len(v[0]) for v in table.values())} times of {len(table)} systems; {len(big)} have 10 or more')
    for name in ('WASP-012', 'WASP-043'):
        r = period_change(*table[name]); print(name, len(table[name][0]), 'times:', r.grade, '|', r.sentence())
    rng, counts = np.random.default_rng(1), defaultdict(int)
    for k, (e, t, s) in big.items():
        P = np.polyfit(e, t - t.min(), 1)[0]
        for _ in range(20):
            counts[period_change(e, t.min() + P * e + rng.normal(0, s), s).grade] += 1
    print('false alarms, constant orbits simulated:', dict(counts))
    e, t, s = table['WASP-043']; r0 = period_change(e, t, s)
    for factor in (3, 5, 10, 20):
        rate = factor * r0.rate_error; quad = rate / (2 * 365.25 / r0.P * 86400 * 1000)
        r = period_change(e, t + quad * (e - r0.ref_epoch) ** 2, s)
        print(f'recovery: {rate:+.1f} ms/yr put in ({factor} errors): {r.grade}, change found {r.rate - r0.rate:+.1f} +- {r.rate_error:.1f}')
    wrong = 0
    for k, (e, t, s) in big.items():
        P = np.polyfit(e, t - t.min(), 1)[0]; fake = t.min() + P * e + rng.normal(0, s); i = int(np.argmax(e)); fake[i] += 5 / 1440; s2 = s.copy(); s2[i] = s.min()
        wrong += period_change(e, fake, s2).grade == CHANGING
    print(f'one planted 5-minute error at the last epoch: {wrong} of {len(big)} called changing')
    print('the table, not constant:')
    for k, v in sorted(big.items()):
        r = period_change(*v)
        if r.grade != CONSTANT or r.delta_bic > 30:
            print(f'  {k:12s} {len(v[0]):4d} times  {r.grade:9s} {r.rate:+8.1f} +- {r.rate_error:5.1f} ms/yr  Delta BIC {r.delta_bic:7.1f}, rescaled {r.rescaled:6.1f}, robust {r.robust:6.1f}, scale {r.scale:.2f}')
