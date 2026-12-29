from metrics import *
from scipy.spatial import ConvexHull, QhullError
from scipy.spatial.distance import cdist
from joblib import Parallel,delayed
def boundary(sorted_scores,q,tol):
    n=len(sorted_scores);k=q*n
    if q==1:return -np.inf,1.
    cut=sorted_scores[n-int(np.ceil(k))]
    a=np.searchsorted(sorted_scores,cut-tol,side='left')
    b=np.searchsorted(sorted_scores,cut+tol,side='right')
    return cut,max(0,min(1,(k-n+b)/(b-a)))
def mass(x,val,tie,tol):
    return np.where(x>val+tol,1.,np.where(x<val-tol,0.,tie))
def area_system(s,g,p,c,out):
    from scipy.stats import rankdata
    rows=[];other=[];peaks=[];perm=[];cent=js(out/'centres.json')[s]['centres']
    ps=p.pivot(index='obs_id',columns='model_id',values='score').loc[g.obs_id]
    obs=g[XYZ].values
    for n in c['grids']:
        with np.load(out/'maps'/f'{s}_{n}.npz',allow_pickle=False)as f:
            X=f['fractions'];assert len(X)==n*n and np.allclose(X.sum(1),1) and X.min()>0
            with np.load(out/'maps'/f'M13_{s}_{n}.npz',allow_pickle=False) as otherfile:
                add={k:otherfile[k]for k in otherfile.files if k.startswith('M13_')}
            with np.load(out/'maps'/f'Z23_{s}_{n}.npz',allow_pickle=False) as stack:
                np.testing.assert_allclose(stack['fractions'],X,atol=1e-14)
                add['Z23_stack']=stack['Z23_stack']
            for k in list(ps.columns):
                if k=='fractions':continue
                z=add[k] if k in add else f[k] if k in f.files else np.full(len(X),np.nan)
                meas=ps[k].values
                complete=np.isfinite(z).all()
                if not complete:
                    other.append(dict(system=s,model_id=k,cells=n*n,valid_area=np.isfinite(z).mean(),status='incomplete' if k in f.files or k in add else 'not_mapped'))
                    if n!=200:continue
                v=np.sort(z);tol=eps(k,c)
                if n==200 and complete:
                    pt=X[z.argmax()];leaders=g.low.values==g.low.max()
                    try:
                        hull=ConvexHull(obs[:,:2]);outside=bool((hull.equations[:,:2]@pt[:2]+hull.equations[:,2]>1e-10).any())
                    except QhullError:outside='degenerate'
                    peaks.append(dict(system=s,model_id=k,x1=pt[0],x2=pt[1],x3=pt[2],maxscore=z.max(),ties=(z>=z.max()-tol).sum(),distance_leader_atpct=50*abs(pt-obs[leaders]).sum(1).min(),outside_hull=outside))
                if k in ['H','W']and len(cent[k])==2:
                    ds=-50*abs(X[:,None,:]-cent[k]).sum(2)
                    assert np.max(abs(ds.max(1)-z))<1e-9
                else:ds=None
                for q in c['budgets']+(['natural']if k.endswith('_mask')else []):
                    if not complete:cut,w=0.,0.
                    elif q=='natural':cut,w=.5,1.
                    else:cut,w=boundary(v,q,tol)
                    a=mass(meas,cut,w,tol)
                    meta=dict(system=s,model_id=k,cells=n*n,q=z.mean() if q=='natural'else q,mode='mask'if q=='natural'else 'area',cut=cut,boundary_weight=w)
                    if ds is not None:
                        aa=mass(ds,cut,w,tol)
                        meta.update(area1=aa[:,0].mean(),area2=aa[:,1].mean(),intersection=aa.min(1).mean(),union=aa.max(1).mean())
                        assert abs(meta['union']-q)<1e-10
                    for sid,b in g.groupby('series_id'):
                        ix=(g.series_id==sid).values
                        if not np.isfinite(meas[ix]).all():continue
                        opts=[(meta,a[ix])] if complete else []
                        if n==200 and q!='natural':
                            cut0,w0=boundary(np.sort(meas[ix]),q,tol)
                            opts.append(({**meta,'mode':'list','cut':cut0,'boundary_weight':w0,'area1':None,'area2':None,'intersection':None,'union':None},mass(meas[ix],cut0,w0,tol)))
                        for h,pr in opts:
                            for t in c['thresholds_mm']:
                                good=b.low.values>=t
                                r=pr[good].mean()if good.any()else np.nan
                                u=pr.mean();bad=pr[~good].mean()if (~good).any()else np.nan
                                rows.append(dict(**h,series=sid,threshold=t,n=len(b),good=good.sum(),U=u,R=r,F=bad,R_minus_U=r-u if not good.all()else np.nan,R_minus_F=r-bad))
                                if n==200 and q==.2 and t==5 and good.any() and not good.all():
                                    N=comb(len(pr),good.sum())
                                    if N<=50000:
                                        alt=pr[np.array(list(combinations(range(len(pr)),good.sum())))].mean(1)
                                    else:alt=pr[np.argsort(np.random.default_rng(20261228).random((50000,len(pr))),axis=1)[:,:good.sum()]].mean(1)
                                    perm.append(dict(series=sid,system=s,model_id=k,mode=h['mode'],draws=len(alt),R=r,U=u,diff=r-u,perm_mean=alt.mean(),p_upper=(alt>=r-1e-12).mean()))
    return rows,other,peaks,perm
def areas(c,out):
    d=read(out/'labels.csv');p=read(out/'predictions.csv').query("variant=='strict'")
    rr=Parallel(n_jobs=c['workers'])(delayed(area_system)(s,g,p[p.system==s],c,out)for s,g in d.groupby('system'))
    a,b,z,t=[pd.DataFrame([v for group in batches for v in group])for batches in zip(*rr)]
    write(out/'area.csv',a);write(out/'area_missing.csv',b);write(out/'peaks.csv',z);write(out/'permutation.csv',t)
    main=a[(a['mode']=='area')&(a.cells==40000)&(a.threshold==5)&(a.q==.2)]
    ref=main.pivot(index=['system','series'],columns='model_id',values='R')
    write(out/'area_H_differences.csv',ref.rsub(ref.H,axis=0).reset_index())
    y=a.groupby(['cells','mode','q','threshold','model_id','system'],as_index=False)[['R','F','U','R_minus_U','R_minus_F']].mean()
    write(out/'area_summary.csv',y.groupby(['cells','mode','q','threshold','model_id'],as_index=False).agg(systems=('system','size'),positive=('R','count'),R=('R','mean'),F=('F','mean'),U=('U','mean'),R_minus_U=('R_minus_U','mean'),R_minus_F=('R_minus_F','mean')))
    print('Area',len(a),'rows',flush=True)
