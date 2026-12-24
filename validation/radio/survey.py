"""
docs/radio-astronomy-research.md: outliers and correlated noise in the residuals of our saved fits, one row for each filter. A first look, not a test.
    python -I survey.py        # reads ~/DEV/firefly-runs
depth_shift is the change of the depth in % when the points over 4 robust sigma are left out; beta the scatter of 20 minute means over that of white noise.
"""
import glob,os,zipfile,sys,re,numpy as np,pandas as pd
R=os.path.expanduser('~/DEV/firefly-runs'); rows=[]
Z=sorted(glob.glob(f'{R}/bound_1222/*_L/firefly/**/*.zip',recursive=True))+sorted(glob.glob(f'{R}/docs_examples_1224/*/firefly/**/*.zip',recursive=True))+sorted(glob.glob(f'{R}/stack_1222/*/firefly/**/*.zip',recursive=True))+sorted(glob.glob(f'{R}/exp_all_allmodes/firefly/*.zip'))
for z in Z:
    if 'failed' in z: continue
    try:
        f=zipfile.ZipFile(z); N=f.namelist(); L=[n for n in N if n.endswith('filter_labels.csv')]; labels=pd.read_csv(f.open(L[0])).label.tolist() if L else ['TESS']
    except Exception as e: continue
    C=[n for n in N if re.search(r'fitted_lightcurves/t0_f\d+_e.*_detrended.csv$',n)]
    by={}
    for n in C:
        d=pd.read_csv(f.open(n)); k=int(re.search(r't0_f(\d+)_e',n).group(1))
        if 'Best fit curve' not in d: continue
        r=(d['Normalised flux']-d['Best fit curve']).to_numpy(float); e=d['Flux uncertainty'].to_numpy(float); m=d['Best fit curve'].to_numpy(float); t=d['Time'].to_numpy(float)
        o=np.argsort(t); r,e,m,t=r[o],e[o],m[o],t[o]
        if len(r)<40: continue
        s=1.4826*np.median(abs(r-np.median(r))); u=r-np.median(r)
        dip=1-m; dep=lambda g:(np.vstack([np.ones(g.sum()),dip[g]]).T)
        fit=lambda g: np.linalg.lstsq(dep(g),(1+0*r+r-dip)[g]-1,rcond=None)[0][1]
        g=abs(u)<4*s; allp=np.ones(len(r),bool)
        frac=np.nan
        if (dip>0).sum()>10 and (dip==0).sum()>10: frac=(-fit(g))/(-fit(allp))-1
        b=max(1,int(round(20/1440/np.median(np.diff(t))))); q=len(r)//b; c=u[:q*b][:].reshape(q,b); clean=np.where(abs(c)<4*s,c,np.nan)
        beta=np.nanstd(np.nanmean(clean,1))/(np.nanstd(clean)/np.sqrt(b)) if q>=8 and b>1 else np.nan
        sd=np.sqrt(1/((1/s**2)*((dip-dip.mean())**2).sum())) if dip.std()>0 else np.nan
        by.setdefault(k,[]).append((len(r),(abs(u)>4*s).sum(),(abs(u)>6*s).sum(),frac,sd,beta,s/np.median(e),np.std(r)/s))
    for k,v in by.items():
        v=np.array(v,float); w=1/v[:,4]**2; ok=np.isfinite(v[:,3])&np.isfinite(w)
        rows.append(dict(run=z.split('firefly-runs/')[1][:26],planet=N[0].split('/')[0],filter=(labels[k] if k<len(labels) else str(k))[-26:],curves=len(v),points=int(v[:,0].sum()),over4=v[:,1].sum()/v[:,0].sum()*100,over6=v[:,2].sum(),depth_shift=100*np.average(v[ok,3],weights=w[ok]) if ok.any() else np.nan,depth_err=100/np.sqrt(w[ok].sum()) if ok.any() else np.nan,beta=np.nanmedian(v[:,5]),scat_err=np.median(v[:,6]),rms_mad=np.median(v[:,7])))
d=pd.DataFrame(rows).drop_duplicates(['planet','filter','points']); pd.set_option('display.width',250); print(d.round(3).to_string()); print('gaussian share over 4 sigma: 0.0063%')
