"""Additional diagnostics for the released Yao maps and chemically held-out folds."""
from .data import *
from .metrics import pairs,win,top
from scipy.interpolate import LinearNDInterpolator
def run():
    a=pd.read_parquet('data/analysis.parquet')
    p=pd.read_parquet('predictions_oof.parquet').set_index('obs_id')
    coords=np.array([(x,y) for x in range(0,101,2) for y in range(0,101-x,2)])
    labels=['AlNiTi','CoFeZr','CoTiZr','CoVZr','FeTiNb','AlCuFe','AlFeGd','AlFeNi','AlMgTi','BFeN','BFeNb','BFeZr','CoFeNb','CoMnNb','CrGePd','CrMoNi','FeHfTa']
    g=pd.read_excel(open('raw/access/M06-predicted GFA by original dataset.xlsx.dat','rb'),header=None)
    assert g.shape==(len(coords),2*len(labels))
    rows=[]; scores=[]
    for i,label in enumerate(labels):
        symbols=re.findall('[A-Z][a-z]?',label);system='-'.join(sorted(symbols))
        f=LinearNDInterpolator(coords,g[2*i].to_numpy())
        for track,h in a[a.system.eq(system)&a.track.isin(['D01_sputter','sputter'])].groupby('track'):
            x=np.array([[json.loads(z)[s] for s in symbols[:2]] for z in h.at_frac])*100
            z=f(x);assert np.isfinite(z).all()
            left,right=pairs(h);t=h.low.to_numpy()
            rows.append(dict(system=system,track=track,grid_column=2*i,points=len(h),exact_2pct=int(np.isclose(x/2,np.rint(x/2),atol=1.e-7,rtol=0).all(1).sum()),pairs=len(left),
                AUC=win(z,left,right)/len(left) if len(left) else None,hit2=top(z,2,t==1)))
            for obs,v in zip(h.obs_id,z):scores.append(dict(obs_id=obs,system=system,M06_interpolated=v))
    save(rows,'data/M06_maps.csv');save(scores,'data/M06_interpolated.csv')
    # Identical systems for comparisons with learned models; separately keep chemical-family strata.
    d=pd.read_csv('series_metrics.csv')
    wh=[]
    rng=np.random.default_rng(20261228)
    for t in ('rod','meltspin','sputter'):
        sub=d[d.track.eq(t)&d.pairs.gt(0)]
        if t=='rod':sub=sub[sub.n.ge(5)]
        if t=='meltspin':sub=sub[~sub.seen]
        for k,m in [('W','CrabNet'),('W','Ward'),('W','negP'),('RF_PW','RF_P'),('W','RF'),('W','H')]:
            for tag,u in [('all',sub)]+list(sub.groupby('family')):
                q=u.pivot(index=['system','series_id'],columns='method',values='C')
                if k not in q or m not in q:continue
                q=q[[k,m]].dropna().groupby(level=0).mean()
                if q.empty:continue
                v=q[k]-q[m]
                l,r=np.quantile(rng.choice(v.to_numpy(),(10000,len(v))).mean(1),[.025,.975]) if len(v)>1 else (np.nan,np.nan)
                wh.append(dict(track=t,family=tag,method=k,against=m,n=len(v),a=q[k].mean(),b=q[m].mean(),delta=v.mean(),lo=l,hi=r))
    save(wh,'data/family_effects.csv')
    # Check the release and ordered test IDs, independently of the summary CSV.
    assert p.index.is_unique and len(p)==len(a)
    ret=[]
    for (t,s,ser),g in a.groupby(['track','system','series_id']):
        i,j=pairs(g);n=len(i)
        if not n:continue
        for m in ['W','negP','RF','RF_P','RF_PW','A0','H','CrabNet']:
            x=p[m].loc[g.obs_id].to_numpy()
            if not np.isfinite(x).all(): continue
            # Float comparison verified directly on the ordered endpoints.
            ret.append([t,s,ser,n,m,float(np.where(x[j]-x[i]>1.e-9,1.,np.where(x[j]-x[i]<-1.e-9,0.,.5)).mean())])
    z=pd.DataFrame(ret,columns=['track','system','series_id','n_pairs','method','recomputed'])
    v=z.merge(d,on=['track','system','series_id','method'],validate='1:1',how='left')
    assert v.C.notna().all() and (v.n_pairs==v.pairs).all() and abs(v.C-v.recomputed).max()<1e-12
    write('logs/independent_check.json',dict(verified_series_metrics=len(z),max_error=abs(v.C-v.recomputed).max()))
if __name__=='__main__':run()
