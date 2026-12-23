"""
HAT-P-36 b: the transit times of Janiak et al. 2026 (doi 10.1093/mnras/stag2198, Table F1, CC BY 4.0; 148 of its rows could be read from the PDF text) against those Firefly 0.60.0 measures in the same TESS transits,
the period and ephemeris they give, and the 61.3 day signal. ADR 0031. Run: python -I times.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
P0,T0=1.327346813,2457885.383994
d=pd.read_csv(HERE / 'janiak2026_table_f1.csv'); m=pd.read_csv(HERE / 'firefly_mid_times_0600.csv'); print(m.head(2).to_string())
m=m[np.isfinite(m.time)].copy(); t=m.time+(2400000.5 if m.time.max()<1e5 else 0); m['En']=np.round((t-T0)/P0).astype(int); m['oc']=(t-T0-P0*m.En)*1440; m['s']=m.error*1440
j=d[d.src=='TESS'].copy(); j['En']=np.round((j['T']-T0)/P0).astype(int); j['oc']=(j['T']-T0-P0*j.En)*1440; j['s']*=1440
q=j.merge(m[['En','oc','s','kept','note']],on='En',suffixes=('_j','_f')); q['d']=q.oc_j-q.oc_f
print(len(j),len(m),len(q),'in both')
def scale(o,s): z=(o-np.average(o,weights=1/s**2))/s; return float((z**2).mean()**.5)
for w,o,s in (('theirs',q.oc_j,q.s_j),('Firefly',q.oc_f,q.s_f)): print(f'{w:8s} O-C mean {o.mean():+.2f} std {o.std():.2f} median {o.median():+.2f}; median error {s.median():.2f} min; scatter over errors {scale(o,s):.1f}')
g=q[(q.oc_j.abs()<3)]; print('without theirs beyond 3 min:',len(g),'std theirs %.2f ours %.2f difference %.2f'%(g.oc_j.std(),g.oc_f.std(),g.d.std()))
print(q[['En','oc_j','s_j','oc_f','s_f','d','kept']].round(2).sort_values('d',key=abs,ascending=False).head(9).to_string(index=False))
def line(x):
    w = 1 / x.s ** 2; A = np.c_[np.ones(len(x)), x.E - x.E.mean()]; C = np.linalg.inv((A * w.values[:, None]).T @ A); y = (x['T'] - T0 - P0 * x.E).values; c = C @ (A.T @ (w.values * y)); chi = float((w.values * (y - A @ c) ** 2).sum() / (len(x) - 2))
    return P0 + c[1], C[1, 1] ** .5 * max(chi, 1) ** .5, chi
for n, x in (('all', d), ('TESS+SPEARNET', d[d.src != 'VarAstro'])): print(n, 'P %.8f +- %.1e (errors scaled), chi2 per point %.0f' % line(x))
# what the quoted ephemeris says of their own times
for n,P,T in (('quoted Eq. 2',1.3274274,2457885.3885),('Kokori 2023',P0,T0)):
    o=(d['T']-T-P*d.E)*1440; print(f'{n}: O-C of their 148 times from {o.min():.0f} to {o.max():.0f} min, std {o.std():.1f}')
# 61.3 d signal in each part; false-alarm by shuffling
from astropy.timeseries import LombScargle
rng=np.random.default_rng(1)
def scan(E,o,s=None):
    f=np.linspace(.0005,.5,40000); return f,LombScargle(E,o,s).power(f)
sets={'all, no errors':(d.E.values,((d['T']-T0-P0*d.E)*1440).values),'TESS+SPEARNET':None,'VarAstro':None,'TESS by Firefly':(m[m.kept==True].En.values,m[m.kept==True].oc.values)}
x=d[d.src!='VarAstro']; sets['TESS+SPEARNET']=(x.E.values,((x['T']-T0-P0*x.E)*1440).values); x=d[d.src=='VarAstro']; sets['VarAstro']=(x.E.values,((x['T']-T0-P0*x.E)*1440).values)
for n,(E,o) in sets.items():
    o=o-np.polyval(np.polyfit(E,o,1),E); f,p=scan(E,o); k=np.argmax(p); near=np.abs(f-.02162)<.0003
    mx=[scan(E,rng.permutation(o))[1].max() for _ in range(150)]
    print(f'{n:16s} n {len(E)} best f {f[k]:.5f} (P {P0/f[k]:.1f} d) power {p[k]:.3f}, chance {np.mean(np.array(mx)>=p[k]):.2f}; at 61.3 d power {p[near].max():.3f}, chance of one as high anywhere {np.mean(np.array(mx)>=p[near].max()):.2f}')
