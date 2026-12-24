"""
docs/radio-astronomy-research.md: the same without the fitted model deciding what an outlier is (distance from a running median), for the three curves that have many.
    python -I outliers.py      # reads ~/DEV/firefly-runs
"""
import glob,os,zipfile,re,numpy as np,pandas as pd
from scipy.ndimage import median_filter
R=os.path.expanduser('~/DEV/firefly-runs')
def curve(z,k):
    f=zipfile.ZipFile(z); n=[x for x in f.namelist() if re.search(rf'fitted_lightcurves/t0_f{k}_e.*_detrended.csv$',x)][0]; d=pd.read_csv(f.open(n)).sort_values('Time'); return [d[c].to_numpy(float) for c in ('Time','Normalised flux','Best fit curve','Flux uncertainty')]
def depth(t,y,m,g,order=2):
    x=(t-t.mean())/np.ptp(t); A=np.vstack([1-m]+[x**i for i in range(order+1)]).T[g]; c,res,_,_=np.linalg.lstsq(A,y[g],rcond=None); r=y[g]-A@c; cov=np.linalg.inv(A.T@A)*r.var(); return -c[0],cov[0,0]**.5
for name,pat,k in (('PRISM','stack_1222/WASP-39_g395h/firefly/*.zip',None),('G140H','stack_1222/WASP-39_g395h/firefly/*.zip',None),('CHEOPS KELT-11','docs_examples_1224/cheops/firefly/*.zip',0)):
    z=glob.glob(f'{R}/{pat}')[0]
    if k is None:
        f=zipfile.ZipFile(z); L=pd.read_csv(f.open([n for n in f.namelist() if n.endswith('filter_labels.csv')][0])).label.tolist(); k=[i for i,l in enumerate(L) if name in l][0]
    t,y,m,e=curve(z,k); allp=np.ones(len(t),bool); print(f'\n{name}: {len(t)} points, cadence {np.median(np.diff(t))*86400:.1f} s, stated error {np.median(e)*1e6:.0f} ppm'); d0,s0=depth(t,y,m,allp); print(f'  all points: depth {d0:.3f} +- {s0:.3f} of the fitted depth')
    for w in (11,31,101):
        r=y-median_filter(y,w,mode='nearest'); s=1.4826*np.median(abs(r-np.median(r)))
        for q in (4,5,8):
            g=abs(r)<q*s; d,sd=depth(t,y,m,g); print(f'  running median of {w}, cut {q}: {(~g).sum()} dropped ({(r[~g]>0).sum()} high, {(r[~g]<0).sum()} low; {((~g)&(m<1)).sum()} in transit), depth {d:.3f} +- {sd:.3f}')
    r=y-median_filter(y,31,mode='nearest'); s=1.4826*np.median(abs(r)); b=~(abs(r)<5*s); runs=np.diff(np.flatnonzero(np.diff(np.r_[0,b,0])))[::2]; print('  runs of flagged points, longest:',sorted(runs)[-6:],'largest deviations (%):',np.round(np.sort(abs(r))[-5:]*100,1)); print('  scatter by tenth of the visit (ppm):',[int(1.4826*np.median(abs(c-np.median(c)))*1e6) for c in np.array_split(r,10)])
