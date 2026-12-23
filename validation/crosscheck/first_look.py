"""ADR 0071: how often the archive contradicts itself, and the duration of the transit in our saved fits against the stated one. Run: python -I first_look.py <csv to write>. Reads ~/DEV/firefly-runs.
"""
import os,sys,glob,json,zipfile,io,math,re
import numpy as np,pandas as pd
H=os.path.expanduser('~/DEV/'); d=pd.read_csv(H+'firefly-runs/bound_1222/data/nasa.csv.gz')
G=6.674e-11; MS=1.98892e30; RS=6.957e8; AU=1.495979e11
P=d.pl_orbper*86400; ar=d.pl_orbsmax*AU/(d.st_rad*RS); a3=(G*d.st_mass*MS*P**2/(4*np.pi**2))**(1/3)/(d.st_rad*RS); k=d.pl_radj*.10276/d.st_rad
e=d.pl_orbeccen.fillna(0); w=np.radians(d.pl_orblper.fillna(90)); g=(1+e*np.sin(w))/np.sqrt(1-e**2)
def t14(a,i,k,g,e,w):
    A=a*g; b=a*np.cos(np.radians(i))*(1-e**2)/(1+e*np.sin(w)); return b,24*d.pl_orbper/np.pi*np.arcsin(np.sqrt(np.clip((1+k)**2-b**2,0,None))/A)
b,T=t14(ar,d.pl_orbincl,k,g,e,w); T0=d.pl_trandur
s=lambda x:np.log(x).replace([np.inf,-np.inf],np.nan).dropna()
print('NASA rows',len(d))
r=s(ar/a3); print('a/R* of the row against Kepler: n',len(r),{f'>{int(100*q)}%':f'{(r.abs()>math.log(1+q)).mean():.1%}' for q in (.05,.1,.2)})
ok=(ar>0)&d.pl_orbincl.notna()&(T0>0)&(k>0); r=s((T/T0)[ok]); nob=int(((b>1+k)&ok).sum())
print('duration from a/R*, i, Rp against the stated one: n',len(r),'does not transit',nob,{f'>{int(100*q)}%':f'{(r.abs()>math.log(1+q)).mean():.1%}' for q in (.05,.1,.2,.5)})
# saved fits
D=d.set_index('pl_name'); rows=[]
for z in glob.glob(H+'firefly-runs/*/**/*.zip',recursive=True):
    try:
        with zipfile.ZipFile(z) as a:
            v=[n for n in a.namelist() if n.endswith('/verdict.json')]; c=[n for n in a.namelist() if n.endswith('output_parameters/Complete_results.csv')]
            if not c: continue
            t=pd.read_csv(io.BytesIO(a.read(c[0])),dtype=str).drop_duplicates('Parameter').set_index('Parameter')['Best']; pl=c[0].split('/')[0]
            if pl not in D.index: continue
            A,i,kk,PP=float(t['a/r*']),float(t['inc']),float(t['rp/r*']),float(t['P']); ee=float(t.get('ecc',0) or 0); ww=math.radians(float(t.get('w',90) or 90))
            bb=A*math.cos(math.radians(i))*(1-ee**2)/(1+ee*math.sin(ww)); gg=(1+ee*math.sin(ww))/math.sqrt(1-ee**2)
            TT=24*PP/math.pi*math.asin(min(1,math.sqrt(max((1+kk)**2-bb**2,0))/(A*gg)))
            rows.append(dict(planet=pl,run=z.split('firefly-runs/')[1].split('/firefly/')[0],b=bb,k=kk,a=A,T=TT,T0=float(D.pl_trandur[pl]),grade=json.loads(a.read(v[0]))['grade'] if v else '-'))
    except Exception as x: pass
f=pd.DataFrame(rows); f['r']=f['T']/f.T0; f.to_csv(sys.argv[1],index=False)
print(len(f),'saved fits of',f.planet.nunique(),'planets'); f['lost']=f.b>1+f.k
print(f.groupby(['lost','grade']).r.describe()[['count','min','25%','50%','75%','max']].round(3))
q=f[~f.lost]; print('that transit, by planet: fitted over stated duration'); print(q.groupby('planet').r.agg(['count','min','median','max']).round(3).to_string())
