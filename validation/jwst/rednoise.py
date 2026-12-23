'''
Where the slow noise of the summed NRS1 curve of WASP-107 b comes from (ADR 0061, F1): our curve against plain sums and against curves whose outliers were removed another way.
Run: python -I rednoise.py <the unzipped run folder of the fit>. It reads the spectra from MAST.
'''
import os
import sys

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from firefly.missions import jwst_spectra as J, jwst
W=sys.argv[1]
det=pd.read_csv(W+'/fitted_lightcurves/t0_f0_e1_detrended.csv').sort_values('Time')
o='jw01224-o003_t003_nirspec_f290lp-g395h-s1600a1-sub2048'
sp=J.read_spectra(J.RemoteFile(J.MAST_FILE,{'uri':f'mast:JWST/product/{o}_x1dints.fits'}))
s=sp['NRS1']; band=jwst._detector_band('G395H',['NRS1']); keep,ins=J.good_channels(s,band)
t=s.time+2400000.5; mt=det['Time'].values; m=np.interp(t,mt,det['Best fit curve'].values); q=(t>=mt.min()-1e-6)&(t<=mt.max()+1e-6)
x=(t-t.mean())/np.ptp(t); A=np.c_[np.ones(len(t)),x,x**2,m-1]
n=32
def look(name,f):
    f=f/np.nanmedian(f); ok=q&np.isfinite(f); c=np.linalg.lstsq(A[ok],f[ok],rcond=None)[0]; r=np.full(len(f),np.nan); r[ok]=(f-A@c)[ok]*1e6
    z=r[ok]; k=len(z)//n; b=z[:k*n].reshape(k,n).mean(1); sc=J.noise(z)
    print(f'{name:58s} rms {z.std():6.0f}  bins {b.std():5.1f} ppm  beta {b.std()/(z.std()/n**.5):.2f} depth {c[3]:.4f}'); return b
F=np.where(np.isfinite(s.flux),s.flux,0.); w=s.wavelength*1000; full=np.isfinite(s.flux).all(0)&keep
rule=J.white_light(s,band).flux
a=look('ours (rule of ADR 0061)',rule)
p=look('plain sum, same channels, no sample left out',F[:,keep].sum(1))
look('plain sum, channels with no missing value',F[:,full].sum(1))
idx=np.where(keep)[0]; look('plain sum, middle 80% of the channels',F[:,idx[len(idx)//10:-len(idx)//10]].sum(1))
mid=np.median(w[keep]); 
B=look('ours, blue half',J.white_light(s,(band[0],mid)).flux); R=look('ours, red half',J.white_light(s,(mid,band[1])).flux)
o1=look('ours, odd channels',np.where(1,F[:,idx[::2]].sum(1),0)); o2=look('ours, even channels',F[:,idx[1::2]].sum(1))
print('bins: ours v plain',np.corrcoef(a,p)[0,1].round(3),' blue v red',np.corrcoef(B,R)[0,1].round(3),' odd v even',np.corrcoef(o1,o2)[0,1].round(3))
print('expected random correlation of',len(a),'bins: +-',round(len(a)**-.5,2))
print('--- outliers removed another way: each channel against its own running median in time, replaced by it')
from scipy.ndimage import median_filter
G=s.flux[:,full]; med=median_filter(G,size=(21,1),mode='nearest'); sg=J.noise(G)
for k in (5,10,20):
    bad=np.abs(G-med)>k*sg; c=look(f'time clip at {k} sigma ({bad.mean()*100:.3f}% of the samples)',np.where(bad,med,G).sum(1)); print('   bins: correlation with ours',np.corrcoef(a,c)[0,1].round(3))
typ=np.median(G,0); rel=G/typ; lev=np.median(rel,1); used=np.abs(rel-lev[:,None])<=10*sg/typ
print('our rule leaves out',f'{(~used).mean()*100:.3f}% of the samples')
