"""
Two scoreboard folders side by side (ADR 0023): for every planet and parameter the value, error and distance from the target in each, how far
the distance moved, and how much the error changed.

    python -I compare.py <baseline folder> <new folder> [consensus.csv]

The folders are the ones `score.py` reads (<Planet_Name>_<n> run folders). Several runs of a planet are averaged as score.py does. `moved` is
the new distance minus the old, in the combined sigma of the target and the new error: negative is closer to the target. A value is flagged
WORSE when it moved by more than 1 sigma, the ADR's criterion for a held-out planet apart from the baseline's own scatter, which is not
known for a single baseline run (the one-run baseline of 2026-12-13); read the flag as "look at this", not as a verdict.

A second table gives the impact parameter b of the fitted a/R* and inclination and says "grazing" or "NO TRANSIT": the distance in sigma rewards wide
errors, so a fit that does not describe a transit can sit within 2 sigma (the 55 Cnc e, KELT-11 b and WASP-127 b baselines of 2026-12-13).
"""
import math
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import score    # noqa: E402

WORSE = 1.0


def distance(value, error, tgt):
    '''Distance of `value` (error `error`) from the target (value, error), in their combined sigma.'''
    return abs(value - tgt[0]) / math.hypot(error, tgt[1])


def compare(old, new, tgt):
    '''
    One row of the comparison. `old` and `new` are (value, error) from the two folders and `tgt` is (value, error) of the target
    or None. Returns a dict: both distances (nan without a target), moved (new minus old, in the new combined sigma), the error
    ratio new/old and whether it is flagged WORSE.
    '''
    if not tgt:
        d_old = d_new = moved = float('nan')
    else:
        d_old, d_new = distance(*old, tgt), distance(*new, tgt)
        moved = (abs(new[0] - tgt[0]) - abs(old[0] - tgt[0])) / math.hypot(new[1], tgt[1])
    return dict(old=old, new=new, d_old=d_old, d_new=d_new, moved=moved, error_ratio=new[1] / old[1] if old[1] else float('nan'),
                worse=bool(moved > WORSE))


def impact_parameter(a_over_rstar, inc):
    '''b = a/R* cos i (a circular orbit) from the fitted values, in degrees for `inc`. An indicative number: it combines two posterior
    means, not the posterior of b. A transit needs b < 1 + k; **b above 1 - k is grazing**, and with b above 1 + k there is no transit at all.'''
    return a_over_rstar * math.cos(math.radians(inc))


def validity(a_over_rstar, inc, k):
    '''"NO TRANSIT" if the fitted values give b above 1 + k, "grazing" if above 1 - k, else "". The distance in sigma cannot see this:
    a fit with huge errors can be within 2 sigma of the target and not describe a transit.'''
    b = impact_parameter(a_over_rstar, inc)
    return 'NO TRANSIT' if b > 1 + k else 'grazing' if b > 1 - k else ''


def folder_results(folder):
    '''{planet: {parameter key: (mean value, mean error)}} over the finished runs of a scoreboard folder.'''
    runs = defaultdict(list)
    for d in sorted(Path(folder).iterdir()):
        m = re.fullmatch(r'(.+)_(\d+)', d.name)
        if d.is_dir() and m:
            r = score.results(d)
            if r:
                runs[m.group(1).replace('_', ' ')].append(r)
    out = {}
    for planet, rs in runs.items():
        out[planet] = {key: (st.mean(r[key][0] for r in rs if key in r), st.mean(r[key][1] for r in rs if key in r))
                       for _, key in score.PARAMS if any(key in r for r in rs)}
    return out


def main(old_folder, new_folder, consensus=HERE / 'consensus_2026-12-11.csv'):
    table = pd.read_csv(consensus)
    old, new = folder_results(old_folder), folder_results(new_folder)
    lines = ['| planet | parameter | old (value +- error) | new | target | old dist | new dist | moved | error new/old | |', '|---|---|---|---|---|---|---|---|---|---|']
    flagged = 0
    for planet in sorted(set(old) & set(new)):
        for label, key in score.PARAMS:
            if key not in old[planet] or key not in new[planet]:
                continue
            tgt, who = score.target(planet, label, table)
            c = compare(old[planet][key], new[planet][key], tgt)
            flagged += c['worse']
            lines.append(f"| {planet} | {label} | {c['old'][0]:.6g} +- {c['old'][1]:.2g} | {c['new'][0]:.6g} +- {c['new'][1]:.2g} | "
                         f"{'none' if not tgt else f'{tgt[0]:.6g} +- {tgt[1]:.2g}'} | {c['d_old']:.1f} | {c['d_new']:.1f} | "
                         f"{c['moved']:+.2f} | {c['error_ratio']:.2f} | {'WORSE' if c['worse'] else ''} |")
    lines += ['', '| planet | b target | b old | b new | k new | validity old | validity new |', '|---|---|---|---|---|---|---|']
    for planet in sorted(set(old) & set(new)):
        o, n = old[planet], new[planet]
        if not all(key in d for d in (o, n) for key in ('a/r*', 'inc', 'rp/r*')):
            continue
        ta, ti = score.target(planet, 'a/R*', table)[0], score.target(planet, 'i', table)[0]
        bt = f'{impact_parameter(ta[0], ti[0]):.2f}' if ta and ti else 'none'
        lines.append(f"| {planet} | {bt} | {impact_parameter(o['a/r*'][0], o['inc'][0]):.2f} | {impact_parameter(n['a/r*'][0], n['inc'][0]):.2f} | "
                     f"{n['rp/r*'][0]:.3f} | {validity(o['a/r*'][0], o['inc'][0], o['rp/r*'][0])} | {validity(n['a/r*'][0], n['inc'][0], n['rp/r*'][0])} |")
    print('\n'.join(lines))
    print(f'\n{flagged} values flagged WORSE (moved away from the target by more than {WORSE:g} sigma). Planets only in one folder: '
          f"{sorted(set(old) ^ set(new)) or 'none'}.")


if __name__ == '__main__':
    main(*sys.argv[1:4])
