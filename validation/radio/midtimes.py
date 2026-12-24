"""
docs/radio-astronomy-research.md: how honest the errors of our mid-times are for faint transits, on simulated curves with white noise.
    python -I midtimes.py      # uses the frozen ~/DEV/firefly-snap-0692
"""
import os,sys,numpy as np,batman
sys.path.insert(0,os.path.expanduser('~/DEV/firefly-snap-0692'))
from firefly.analysis.ephemeris import fit_midtime,transit_shape
rng=np.random.default_rng(7); P,rp,a,inc=3.,0.1,9.,88.; t=np.arange(-.2,.2,2/1440); sh=transit_shape(P,rp,a,inc); m=batman.TransitModel(sh,t).light_curve(sh); t14=np.ptp(t[m<1])*1440
x=np.vstack([m,m*t]).T; flat=np.vstack([np.ones(len(t)),t]).T; r=m-flat@np.linalg.lstsq(flat,m,rcond=None)[0]; S1=np.sqrt((r**2).sum())
print('S/N  timed  std(z) robust(z)  |z|>3')
for S in (5,6,7,8,10,12,15,20,30):
    z=[]
    for _ in range(1500):
        s=S1/S; f=fit_midtime(t,m+rng.normal(0,s,len(t)),np.full(len(t),s),rng.uniform(-.01,.01),t14,P,rp,a,inc)
        if not isinstance(f,str): z.append(f.time/f.error)
    z=np.array(z); print(f'{S:3d}  {len(z)/1500:5.2f}  {z.std():5.2f}  {1.4826*np.median(abs(z-np.median(z))):5.2f}   {(abs(z)>3).mean()*100:4.1f}%')
