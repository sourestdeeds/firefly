"""
docs/atmosphere-research.md: Rp/R* of every filter of our saved fits against the best measured one of its fit, in scale heights. A first look, not a test.
    python -I scale_heights.py        # reads ~/DEV/firefly-runs
"""
import sys,os,glob,zipfile,io,math,re; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')); os.chdir(os.path.expanduser('~/DEV/firefly-runs/jumps_1224'))
import pandas as pd,numpy as np
from firefly.prior import archive
archive.catalog.load(); N=archive.catalog.nasa
R_J,R_S,M_J,G,kB,amu=7.1492e7,6.957e8,1.89813e27,6.674e-11,1.380649e-23,1.66054e-27
def H(p,a_rs,mu=2.3):
    r=N[N.pl_name==p].iloc[0]; T=r.st_teff*math.sqrt(1/(2*a_rs)); g=G*r.pl_bmassj*M_J/(r.pl_radj*R_J)**2; h=kB*T/(mu*amu*g); return h/(r.st_rad*R_S),T,g,h/1e3
print([c for c in N.columns if 'mass' in c][:6])
rows=[]; seen=set()
for z in sorted(glob.glob(os.path.expanduser('~/DEV/firefly-runs/**/firefly/*.zip'),recursive=True)):
    try:
        f=zipfile.ZipFile(z); n=f.namelist(); l=[x for x in n if x.endswith('filter_labels.csv')]
        if not l: continue
        L=pd.read_csv(f.open(l[0])).label.tolist()
        if len(L)<2: continue
        t=pd.read_csv(f.open([x for x in n if x.endswith('output_parameters/Complete_results.csv')][0]),dtype=str); p=n[0].split('/')[0]
        k={int(r.Filter):(float(r.Best),float(r.Error)) for r in t[t.Parameter=='rp/r*'].itertuples() if r.Filter.isdigit()}; a=float(t[t.Parameter=='a/r*'].Best.iloc[0]); h,T,g,km=H(p,a)
        w={i:1/v[1]**2 for i,v in k.items()}; ref=sorted(k.values())[len(k)//2][0]; best=min(k.values(),key=lambda v:v[1])
        for i,v in k.items():
            d=(v[0]-best[0])/h; e=math.hypot(v[1],best[1])/h; key=(p,L[i],round(d,1))
            if key in seen or v==best: continue
            seen.add(key); rows.append(dict(planet=p,filter=L[i][:34],k=v[0],H=d,err=e,sig=abs(d)/e,run=z.split('firefly-runs/')[1][:30]))
    except Exception as e: print(z[-40:],repr(e)[:90])
d=pd.DataFrame(rows); print(len(d),'filters against the best one of their fit'); print(d.assign(size=d.H.abs()).size)
for p in ('HAT-P-26 b','WASP-39 b','HAT-P-36 b','WASP-43 b'):
    try: print(p,'H/R* %.5f T %.0f g %.1f H %.0f km'%H(p,{'HAT-P-26 b':12.5,'WASP-39 b':11.4,'HAT-P-36 b':4.87,'WASP-43 b':4.86}[p]))
    except Exception as e: print(p,e)
pd.set_option('display.width',200); far=d[(d.H.abs()>5)&(d.sig>3)]; print('over 5 H and 3 errors:',len(far)); print(far.sort_values('H').round(3).to_string(index=False)[:5000])
print('within:',len(d)-len(far)); print(d[(d.H.abs()<=5)|(d.sig<=3)].groupby(['planet']).size())
h=H('HAT-P-36 b',4.87)[0]; print('Janiak bands: Johnson R - Sloan r = %.1f H; TESS (0.1080) - Sloan i (0.1186) = %.1f H'%((.1271-.1180)/h,(.1080-.1186)/h), '; ours 0.1217 - 0.1186 = %.1f'%((.1217-.1186)/h))
