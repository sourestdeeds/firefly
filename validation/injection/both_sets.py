"""Both sets of injections (ADR 0050 and the second set of ADR 0086) scored together, by the medians.    python -I both_sets.py"""
import sys,os,numpy as np,pandas as pd
sys.path.insert(0,os.path.expanduser('~/DEV/firefly-wt/results1225/validation/injection'))
from reported import medians
I=os.path.expanduser('~/DEV/firefly-runs/inject_1221/')
S={n:medians(I+n) for n in('default','fresh')};S={n:d[d.grade!='no valid solution'] for n,d in S.items()};A=pd.concat(S.values())
for n,d in [*S.items(),('both',A)]:
    print(n,len(d))
    for p in'kab':
        z=d[f'z_{p}'];print(f'   {p}: within 1 {100*(z.abs()<1).mean():.1f}%, within 2 {100*(z.abs()<2).mean():.1f}%, too small by {z.abs().quantile(.683):.2f}, median z {z.median():+.2f}')
t=pd.DataFrame({n:d.groupby('star').z_k.apply(lambda z:(z.abs()<1).mean()) for n,d in S.items()});t['both']=A.groupby('star').z_k.apply(lambda z:(z.abs()<1).mean());print((100*t).round(0).to_string())
rng=np.random.default_rng(86);u=np.unique(A.star)
for n,d in [*S.items(),('both',A)]:
    w=(d.z_k.abs()<1).to_numpy();s=d.star.to_numpy();r=[np.mean(np.concatenate([w[s==c] for c in rng.choice(u,8)])) for _ in range(4000)];print(n,'stars drawn again, 68% region of within 1:',np.percentile(r,[16,84]).round(3),'95%:',np.percentile(r,[2.5,97.5]).round(3))
