import time
from dataio import *
import xlit,extra,physical
from sklearn.ensemble import RandomForestRegressor
from scipy.optimize import linprog
from joblib import Parallel, delayed
from threadpoolctl import threadpool_limits
clock=time.perf_counter
ABC=['RF_base','RF_BP','RF_BPH','RF_BPW','RF_BPfixed','M12_frac','M12_random']
def raw(v):return list(map(dict,[zip(s.split('-'),x) for s,x in zip(v.system,v[XYZ].values)]))
def static(e,X,m):
    a=base(X,m)
    a.update(physical.scores(e,X,radii,heats))
    a.update(xlit.formulas(e,X,heats))
    a['gamma3_clip']=np.maximum(0,1.006*a['gamma3']-.1746)
    return a
def fields(e,X,m):
    U=rfX(e,X);scores=base(X,m)
    J=np.c_[U,scores['B_delta_Hmix'],scores['negP']]
    rand=np.random.default_rng(20261228).normal(size=(len(ELEMENTS),22))[[ELEMENTS.index(z)for z in e]]
    mu=X@rand;dev=(abs(rand-mu[:,None,:])*X[:,:,None]).sum(1)
    mode=np.where(np.isclose(X,X.max(1,keepdims=True),atol=1e-12,rtol=0)[:,:,None],rand,np.inf).min(1)
    rr=np.stack([np.broadcast_to(f,mu.shape)for f in [rand.min(0),rand.max(0),np.ptp(rand,axis=0),mu,dev,mode]],axis=2)
    return [U,J,*[np.c_[J,distances(X,m,k)]for k in ('H','W','fixed')],U[:,:len(ELEMENTS)],np.c_[U[:,:-132],rr.reshape(len(X),132)]]
def weighted(d):
    return (1/(d.groupby('system').series_id.transform('nunique')*d.groupby('series_id').obs_id.transform('size'))).values
def lad(z,y,w):
    n=len(y);mid=np.median(z);scale=max(np.ptp(z),1e-15);A=np.c_[np.ones(n),(z-mid)/scale]
    r=linprog(np.r_[0,0,w],A_ub=np.block([[A,-np.eye(n)],[-A,-np.eye(n)]]),b_ub=np.r_[y,-y],bounds=[(None,None)]+[(0,None)]*(n+1),method='highs')
    assert r.success
    b=r.x[1]/scale
    return r.x[0]-b*mid,b
def calibrate(A,u):
    out={};w=weighted(u)
    for k in A:
        if k in ['H15','gamma3','gamma3_clip','Random']or k.endswith('_mask'):continue
        if np.isfinite(A[k]).all():
            out[k]=lad(A[k].values,u.low.values,w)
    return out
def forest(seed,n=500):
    return RandomForestRegressor(n_estimators=n,min_samples_leaf=2,max_features=.5,random_state=seed,n_jobs=1)
def mean(a):return np.mean(a,axis=0)
def grid(n):
    i,j=np.triu_indices(n);j=n-1-j
    a=np.column_stack([i,j])+1/3
    b=a[i+j<n-1]+1/3
    u=np.vstack([a,b])/n
    assert len(u)==n*n
    return np.c_[u,1-u.sum(1)]
def tabulate(d,geo):
    arr=[];fs=[];dist=[]
    for s,g in d.groupby('system'):
        e=tuple(s.split('-'));X=g[XYZ].values;m=geo[s]
        arr.append(pd.DataFrame(static(e,X,m),index=g.obs_id))
        fs.append((g.obs_id,fields(e,X,m)))
        dist.append(pd.DataFrame({f'd{k}{i+1}':z for k in ('H','W','fixed','H15')for i,z in enumerate(distances(X,m,k).T)},index=g.obs_id))
    F=[pd.concat([pd.DataFrame(v[j],index=ids)for ids,v in fs])for j in range(len(ABC))]
    return pd.concat(arr),F,pd.concat(dist)
def calc(name,u,te,c,geo,A,F,out,maps,validate=False):
    start=clock();seeds=c['seeds'];prefix='blocked' if name=='blocked' else 'strict'
    y=u.low.values;tr=raw(u);w=weighted(u);w=w/w.mean()
    Z=[a.loc[u.obs_id].values for a in F]
    base_hash=digest('\n'.join(u.obs_id))
    th=digest('\n'.join(f'{i}|{j:.17g}' for i,j in zip(u.obs_id,y)))
    cal=calibrate(A.loc[u.obs_id],u)
    xx=[xlit.fit(tr,y,k,heats) for k in seeds]
    ex=[extra.fit(tr,y,k,heats) for k in seeds]
    rf=[forest(k).fit(Z[0],np.log10(y),sample_weight=w)for k in seeds]
    ok=np.logical_and.reduce([np.isfinite(z).all(axis=1) for z in Z])
    ab={k:[forest(seed,100).fit(z[ok],np.log10(y[ok]),sample_weight=w[ok])for seed in seeds] if ok.sum()>1 else [] for k,z in zip(ABC,Z)}
    const=np.median(y)
    prepared=clock()-start
    pr=[];ss=[];fitlog=[];cost=[];diagnostic=[]
    for s,g in te.groupby('system'):
        g=g.sample(frac=1,random_state=seeds[0]);e=tuple(s.split('-'));X=g[XYZ].values;m=geo[s]
        def models(x,cache=None):
            vals=[f(e,x,only=xlit.MODELS) for f in xx]
            for v,f in zip(vals,ex):v.update(f(e,x))
            z=fields(e,x,m) if cache is None else cache
            for i,v in enumerate(vals):
                v['RF']=rf[i].predict(z[0])
                for j,k in enumerate(ABC):
                    v[k]=ab[k][i].predict(z[j]) if ab[k] and np.isfinite(z[j]).all() else np.full(len(x),np.nan)
            return {k:np.array([v[k]for v in vals])for k in vals[0]}
        def combine(st,loaded):
            a={k:mean(v)for k,v in loaded.items()}
            for k in ['RF',*ABC]:a[k]=10**a[k]
            a.update(st);a['Median']=np.full(len(a['RF']),const)
            return a
        v=models(X,[a.loc[g.obs_id].values for a in F])
        st={k:t.values for k,t in A.loc[g.obs_id].items()}
        pred=combine(st,v)
        if validate:
            back=models(X[::-1])
            for key in v:np.testing.assert_allclose(v[key],back[key][:,::-1],rtol=1e-10,atol=1e-10,equal_nan=True)
        for k,p in pred.items():
            if prefix=='blocked' and k not in v and k not in cal and k!='Median':continue
            ix=np.arange(len(tr))
            if k in xlit.MODELS:ix=xx[0].used[k]
            if k in ABC:ix=ix[ok]
            if k.endswith('_pruned'):ix=ix[extra.pruned_indices(tr,e)]
            if k in st and k not in cal:ix=ix[:0]
            th=digest('\n'.join(f'{i}|{j:.17g}' for i,j in zip(u.obs_id.iloc[ix],y[ix])))
            a,b=cal.get(k,(np.nan,np.nan))
            fitlog.append(dict(fold=name,system=s,model_id=k,variant=prefix,train_ID_hash=base_hash,n_train=len(ix),a=a,b=b,zero_slope=b==0,train_ids=' '.join(u.obs_id.iloc[ix]),test_n=len(g)))
            mm=(p if k in v and k not in ('X21_C','X21_R') or k in ['Median','gamma3_clip'] else 1.006*p-.1746 if k=='gamma3' else a+b*p)
            if k in v:
                for seed,row in zip(seeds,v[k]):
                    ss.extend((name,i,k,seed,z) for i,z in zip(g.obs_id,row))
            sd=np.std(v[k],axis=0) if k in v else np.zeros(len(p))
            for j,t in enumerate(g.itertuples()):
                good=np.isfinite(p[j]);code=m['status'].get(k,'missing_properties_or_domain')
                pr.append((c['snapshot'],name,t.obs_id,s,t.series_id,t.source_group,k,prefix,'mean3' if k in v else 'fixed',mean(v[k][:,j]) if k in v else p[j],p[j],mm[j],p[j] if k=='X21_C' else np.nan,'ok'if good else'missing','' if good else code,th if len(ix)else '',sd[j],len(ix),t.panel))
        if prefix=='strict':
            for i,t in enumerate(g.itertuples()):
                diagnostic.append(dict(obs_id=t.obs_id,s=s,entropy=pred['entropy'][i],gamma3=pred['gamma3'][i],correction=pred['gamma3'][i]-pred['entropy'][i]**3))
        if maps and prefix=='strict':
            for n in c['grids']:
                T=grid(n);batches=[]
                for j in range(0,len(T),12000):
                    t=T[j:j+12000]
                    batches.append(combine(static(e,t,m),models(t)))
                z={k:np.concatenate([a[k]for a in batches])for k in batches[0]}
                np.savez_compressed(out/'maps'/f'{s}_{n}.npz',fractions=T,**z)
            def first(x):
                return -50*abs(x[:,None,:]-np.array(m['centres']['H'])).sum(2).min(1) if m['centres']['H']else np.full(len(x),np.nan)
            for n,coords in [(len(X),X),(40000,grid(200))]:
                for k in ['RF','X20_RF']:
                    def second(t):
                        if k=='RF':
                            z=rfX(e,t);return 10**mean([a.predict(z)for a in rf])
                        return mean([a(e,t,only={k})[k]for a in xx])
                    for mode in ['full','H','H_then_model']:
                        samples=[]
                        for repeat in range(3):
                            t0=clock();z=coords
                            if mode!='full':
                                ir=np.argsort(-first(z),kind='stable');z=z[ir[:max(2,int(np.ceil(.2*n)))]]
                            if mode!='H':np.argsort(-second(z),kind='stable')
                            samples.append(clock()-t0)
                        cost.append(dict(system=s,n=n,model=k,mode=mode,fit_all_s=prepared,repeats=3,median_s=np.median(samples),min_s=min(samples),max_s=max(samples),device='CPU',threads=1))
    print('completed',name,len(pr),round(clock()-start,2),'s',flush=True)
    return pr,ss,fitlog,cost,diagnostic
COLS='snapshot fold obs_id system series source_group model_id variant seed raw_score score pred_mm p_ge5 status reason train_hash seed_sd n_train panel'.split()
def setup(d,b,c,out):
    geo={};cost=[]
    for s in sorted(set(d.system)|set(b.system)):
        t=clock();geo[s]=geometry(s,c);cost.append(dict(system=s,centres_s=clock()-t))
    dump(out/'centres.json',geo);write(out/'preparation.csv',cost)
    A,F,D=tabulate(pd.concat([d,b[~b.obs_id.isin(d.obs_id)]]),geo)
    write(out/'distances.csv',D.reset_index());return geo,A,F
def predict(c,out,maps=True):
    old,d,b=load(c);(out/'maps').mkdir(exist_ok=True)
    geo,A,F=setup(d,b,c,out)
    vals=Parallel(n_jobs=c['workers'],backend='loky')(delayed(calc)(name,u,te,c,geo,A,F,out,maps,True) for name,u,te in folds(d,b,c,out))
    pr,ss,fl,cost,dg=[[q for a in batch for q in a]for batch in zip(*vals)]
    p=pd.DataFrame(pr,columns=COLS)
    if not c.get('new_csv'):
        ref=read(W/'predictions.csv').set_index('obs_id')
        checks=[]
        for k in ['RF','W','negP','H','H15']:
            t=p[(p.variant=='strict')&(p.model_id==k)].set_index('obs_id')
            x=ref['h15_core' if k=='H15'else k].reindex(t.index)
            np.testing.assert_allclose(t.raw_score,x,rtol=0,atol=1e-9,equal_nan=True)
            checks.append(dict(model=k,n=x.count(),max_error=(t.raw_score-x).abs().max(),test='R9 raw'))
        write(out/'row_checks.csv',checks)
    write(out/'predictions.csv',p);write(out/'seeds.csv',pd.DataFrame(ss,columns='fold obs_id model_id seed raw_score'.split()))
    write(out/'fits.csv',fl);write(out/'cost.csv',cost);write(out/'gamma_diagnostic.csv',dg)
def extended(c,out):
    _,d,_=load(c);x=d06(d,out,c)
    train=[]
    for z in x.composition:
        a=json.loads(z);train.append({k:v/sum(a.values()) for k,v in a.items() if v>0})
    rows=[];logs=[]
    fs=[xlit.fit(train,x.low.values,seed,heats)for seed in c['seeds']]
    for k in xlit.MODELS:
        logs.append(dict(model_id=k,n=len(fs[0].used[k]),train_ids=' '.join(x.obs_id.iloc[fs[0].used[k]])))
    for s,g in d.groupby('system'):
        sub=[f(tuple(s.split('-')),g[XYZ].values,only=xlit.MODELS)for f in fs]
        for k in xlit.MODELS:
            a=mean([v[k]for v in sub])
            for i,z in zip(g.obs_id,a):rows.append(dict(obs_id=i,system=s,model_id=k,score=z,independence='unknown',variant='D06_proxy',pred_mm=z if k not in ('X21_C','X21_R')else np.nan))
    write(out/'extended.csv',rows);write(out/'splits/extended_ids.csv',logs)
