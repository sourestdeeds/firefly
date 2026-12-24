"""ADR 0071, step 2: the look at the saved fits that the rule for a/R* from the star was made on. Run: python -I star_look.py <folder with features.csv and fits2.csv of score_duration.py>."""

import os,io,glob,math,zipfile,sys
import numpy as np,pandas as pd
H=os.path.expanduser('~/DEV/'); T=sys.argv[1]
d=pd.read_csv(T+'/fits2.csv'); t=pd.read_csv(T+'/features.csv').drop_duplicates(['planet','k','a','inc']); d=d.merge(t[['run','planet','a','k','inc','zip','true_a']],on=['run','planet','a'],how='left').drop_duplicates(['run','a'])
n=pd.read_csv(H+'firefly-runs/bound_1222/data/nasa.csv.gz').set_index('pl_name'); G,MS,RS=6.674e-11,1.98892e30,6.957e8
rows=[]
for r in d.itertuples():
    p=glob.glob(f"{glob.escape(H+'firefly-runs/'+r.run)}/firefly/**/{glob.escape(str(r.zip))}",recursive=True); u=[]
    if p:
        with zipfile.ZipFile(p[0]) as z:
            c=[x for x in z.namelist() if x.endswith('output_parameters/Complete_results.csv')]; q=pd.read_csv(io.BytesIO(z.read(c[0])),dtype=str)
            f=lambda k:pd.to_numeric(q[q.Parameter==k].Best,errors='coerce').to_numpy(); u=[(a,b) for a,b in zip(f('q0'),f('q1'))]
    s=n.loc[r.planet]; em=max(abs(s.get('st_masserr1',np.nan)) if s.get('st_masserr1',np.nan)==s.get('st_masserr1',np.nan) else 0,.05*s.st_mass)/s.st_mass; er=max(abs(s.st_raderr1) if s.st_raderr1==s.st_raderr1 else 0,.042*s.st_rad)/s.st_rad
    P=s.pl_orbper*86400; a=(G*s.st_mass*MS*P*P/(4*math.pi**2))**(1/3)/(s.st_rad*RS); e=s.pl_orbeccen if s.pl_orbeccen==s.pl_orbeccen else 0; w=math.radians(s.pl_orblper if s.pl_orblper==s.pl_orblper else 90); g=(1+e*math.sin(w))/math.sqrt(1-e*e)
    err=math.hypot(em/3,er); rows.append(dict(run=r.run,planet=r.planet,truth=r.truth,dur=r.flagged,a=r.a,astar=a*g,err=err,off=r.a/(a*g)-1,sig=(r.a/(a*g)-1)/err,edge=any(min(x,y)<.02 or max(x,y)>.98 for x,y in u)))
x=pd.DataFrame(rows); x['star']=(x.sig.abs()>3)&(x.off.abs()>.1)
print('star check, beyond 3 errors and 10%:'); print(pd.crosstab([x.truth,x.dur],x.star).to_string()); print('limb darkening at an edge:'); print(pd.crosstab([x.truth,x.dur],x.edge).to_string())
print(x[(x.star|x.edge)&~x.dur].round(3)[['run','planet','truth','a','astar','err','sig','star','edge']].to_string(index=False,max_colwidth=44))
print('far and not caught by the duration:'); print(x[(x.truth=='far')&~x.dur].groupby('planet').agg(n=('a','size'),a=('a','median'),astar=('astar','median'),sig=('sig','median')).round(2).to_string())
print('typical error of a/R* from the star: %.1f%%'%(100*x.groupby('planet').err.first().median()))
print('=================== several stars')
D=H+'firefly-runs/bound_1222/data/'; eu=pd.read_csv(D+'eu.csv.gz').drop_duplicates('name').set_index('name'); oe=pd.read_csv(D+'oec.csv.gz').drop_duplicates('name').set_index('name')
def ast(P,m,r): return (G*m*MS*(P*86400)**2/(4*math.pi**2))**(1/3)/(r*RS) if m==m and r==r and m>0 and r>0 else np.nan
def stars(p):
    s=n.loc[p]; P=s.pl_orbper; o={'nasa':ast(P,s.st_mass,s.st_rad)}
    if p in eu.index: o['eu']=ast(P,eu.star_mass[p],eu.star_radius[p])
    if p in oe.index: o['oec']=ast(P,oe.hoststar_mass[p],oe.hoststar_radius[p])
    return o
A=pd.DataFrame({p:stars(p) for p in n.index}).T; two=A.nasa.notna()&A.eu.notna(); r=np.log(A.eu/A.nasa)[two]; print('NASA against EU: n',two.sum(),{q:f'{(r.abs()>math.log(1+q)).mean():.1%}' for q in (.05,.1,.2)}); two=A.nasa.notna()&A.oec.notna(); r=np.log(A.oec/A.nasa)[two]; print('NASA against OEC: n',two.sum(),{q:f'{(r.abs()>math.log(1+q)).mean():.1%}' for q in (.05,.1,.2)})
print('identical to 0.1%: EU',f"{(np.log(A.eu/A.nasa).abs()<.001).sum()/ (A.eu.notna()&A.nasa.notna()).sum():.1%}",'OEC',f"{(np.log(A.oec/A.nasa).abs()<.001).sum()/(A.oec.notna()&A.nasa.notna()).sum():.1%}")
print(A.loc[['WASP-12 b','55 Cnc e','HD 3167 b','HAT-P-26 b','KELT-11 b','HD 118203 b','HAT-P-36 b','WASP-43 b','WASP-39 b']].round(2).to_string())
x=x[~x.run.str.contains('plato|inject')].copy()
def flag(r):
    e=n.loc[r.planet]; sig=e.pl_orbeccen>=2.45*e.pl_orbeccenerr1; w=math.radians(e.pl_orblper if e.pl_orblper==e.pl_orblper else 90); g=(1+e.pl_orbeccen*math.sin(w))/math.sqrt(1-e.pl_orbeccen**2) if sig else 1.
    v=[k*g for k in A.loc[r.planet].dropna()]; off=[r.a/k-1 for k in v]; return all(abs(o)>.10 and abs(o)>3*r.err for o in off), min(off,key=abs)
x[['all','least']]=[flag(r) for r in x.itertuples()]
print(pd.crosstab([x.truth,x.dur],x['all']).to_string()); print(x[x['all']][['run','planet','truth','a','least','dur']].round(3).to_string(index=False,max_colwidth=40))
print('real fits far off, caught by neither:'); print(x[(x.truth=='far')&~x['all']&~x.dur][['run','planet','a','least']].round(3).to_string(index=False,max_colwidth=40))
