"""ADR 0049: which of the features separate the fits that are right from those that are not? python -I explore.py features.csv"""
import sys
import numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]).drop_duplicates(['planet', 'k', 'a', 'inc'])          # a run copied to a second folder counts once
d = d[d.true_a.notna()].copy()
for key in ('a', 'inc', 'k'):                 # distance from the published value in the two errors combined
    d[f'z_{key}'] = (d[key] - d[f'true_{key}']) / np.hypot(d[f'{key}_err'], d[f'true_{key}_err'])
d['rel_a'], d['rel_k'], d['d_inc'] = d.a / d.true_a - 1, d.k / d.true_k - 1, d.inc - d.true_inc
d['no_transit'] = d.b > 1 + d.k
d['far'] = ~d.no_transit & ((d.rel_a.abs() > .10) | (d.rel_k.abs() > .05) | (d.d_inc.abs() > 5))
d['label'] = np.where(d.no_transit, 'no transit', np.where(d.far, 'far', 'near'))
print(len(d), 'different fits'); print(pd.crosstab(d.planet, d.label).to_string())
f = ['wrong_level', 'depth_sigma', 'k_err', 'rp_narrowing', 'inc_narrowing', 'a_narrowing', 'inc_pull', 'a_pull', 'at_limit', 'chi2_per_point', 'beta_folded', 'batches_a/r', 'batches_inc', 'batches_rp', 'b']
d['k_snr'] = d.k / d.k_err; f.append('k_snr')
q = lambda s: ' '.join(f'{v:9.3g}' for v in s.quantile([0, .1, .5, .9, 1])) if s.notna().any() else '-'
for name in f:
    s = d[name].abs() if name.endswith('pull') else d[name]
    print(f'{name:16s}', ' | '.join(f'{l[:4]} {q(s[d.label == l])}' for l in ('near', 'far', 'no transit')))
print(d[d.label == 'far'][['run', 'planet', 'rel_a', 'rel_k', 'd_inc', 'b', 'k_snr', 'a_pull', 'inc_pull', 'a_narrowing', 'inc_narrowing', 'beta_folded', 'batches_a/r', 'nlive']].sort_values('planet').round(2).to_string(index=False, max_colwidth=34))
