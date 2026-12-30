"""Z23 stacking adaptation, fully nested. From GFA_Benchmark in LIT environment:
python -B literature_models/assets/xlit/z23.py --config literature_models/config.json --out DIR --maps
"""
import sys, os
from pathlib import Path
for env in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[env]="1"
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"src"))
sys.path.insert(0,str(Path.cwd()))
from dataio import *
from metrics import by_series, summary
from sklearn.linear_model import LinearRegression
from sklearn.neighbors import KNeighborsRegressor
from xgboost import XGBRegressor
from joblib import Parallel,delayed
from threadpoolctl import threadpool_limits
import argparse


def dnn(x,y,test,seed):
    """Three hidden layers, dropout and Adam with L2 on kernel matrices."""
    rng=np.random.default_rng(seed)
    dims=[x.shape[1],162,84,16,1]
    param=[]
    for a,b in zip(dims,dims[1:]):
        param.extend([rng.normal(0.,np.sqrt(2./a),size=(a,b)),np.zeros(b)])
    m=[np.zeros_like(z) for z in param]
    v=[np.zeros_like(z) for z in param]
    step=0
    for epoch in range(200):
        order=rng.permutation(len(x))
        for start in range(0,len(order),50):
            ix=order[start:start+50]
            layer=[x[ix]]
            deriv=[]
            for n in (0,2,4):
                z=layer[-1]@param[n]+param[n+1]
                mask=((z>0)&(rng.random(z.shape)>.5))*2.
                layer.append(z*mask)
                deriv.append(mask)
            grad=[None]*8
            delta=2*(layer[-1]@param[6]+param[7]-y[ix,None])/len(ix)
            for j in (3,2,1,0):
                n=2*j
                grad[n]=layer[j].T@delta+2.57e-5*param[n]
                grad[n+1]=delta.sum(axis=0)
                if j:
                    delta=(delta@param[n].T)*deriv[j-1]
            step+=1
            for j,g in enumerate(grad):
                m[j]=.9*m[j]+.1*g
                v[j]=.999*v[j]+.001*g*g
                param[j]-=1.86e-3*(m[j]/(1-.9**step))/(np.sqrt(v[j]/(1-.999**step))+1.e-8)
    return forward(test,param),param


def forward(test,param):
    z=test
    for n in (0,2,4):
        z=np.maximum(0.,z@param[n]+param[n+1])
    return (z@param[6]+param[7])[:,0]


def base_models(x,y,test,seeds):
    with threadpool_limits(1):
        knn=KNeighborsRegressor(n_neighbors=5,algorithm="kd_tree").fit(x,y)
        a=knn.predict(test)
        batch=[];nets=[];boosters=[]
        for seed in seeds:
            est=XGBRegressor(n_estimators=180,learning_rate=.053,max_depth=7,min_child_weight=15,
                             random_state=seed,n_jobs=1,tree_method="exact").fit(x,y)
            b=est.predict(test)
            z,params=dnn(x,y,test,seed)
            batch.append(np.column_stack([a,b,z]))
            nets.append(params)
            boosters.append(est)
        # With all row and column sampling disabled the fitted boosters are usually identical.
        if all(est.get_booster().save_raw()==boosters[0].get_booster().save_raw() for est in boosters[1:]):
            boosters=boosters[:1]
    return np.array(batch),(knn,boosters,nets)


def surface(name,base,stack,grids,out,test,reference):
    from predict import grid
    idx=[ELEMENTS.index(q) for q in name.split("-")]
    def evaluate(x):
        a=np.zeros((len(stack),len(x),3))
        for i,(knn,boosters,nets) in enumerate(base):
            near=knn.predict(x)
            boost=[f.predict(x) for f in boosters]
            for j,(weights,meta) in enumerate(stack):
                a[j,:,0]+=weights[i,0]*near
                a[j,:,1]+=weights[i,1]*boost[j%len(boost)].astype(float)
                a[j,:,2]+=weights[i,2]*forward(x,nets[j])
        return np.mean([meta.predict(a[j]) for j,(_,meta) in enumerate(stack)],axis=0)
    with threadpool_limits(1):
        np.testing.assert_allclose(evaluate(test),reference,rtol=1.e-12,atol=1.e-12)
        for n in grids:
            coords=grid(n)
            result=np.empty(len(coords))
            for i in range(0,len(coords),4096):
                y=coords[i:i+4096]
                a=np.zeros((len(y),len(ELEMENTS)))
                a[:,idx]=y
                result[i:i+len(y)]=evaluate(a)
            assert np.isfinite(result).all()
            np.savez_compressed(out/"maps"/f"Z23_{name}_{n}.npz",fractions=coords,Z23_stack=result)
    print("Z23 mapped",name,flush=True)


def run(c,out,maps=False):
    out=P(out)
    out.mkdir(parents=True,exist_ok=True)
    _,d,b=load(c)
    everything=pd.concat([d,b],ignore_index=True).drop_duplicates("obs_id").set_index("obs_id",drop=False)
    # A fixed, chemistry-only vocabulary is shared with the project baseline.
    x=pd.DataFrame(np.zeros((len(everything),len(ELEMENTS))),index=everything.index,columns=ELEMENTS)
    for s,g in everything.groupby("system"):
        x.loc[g.index,s.split("-")]=g[XYZ].values
    assert np.allclose(x.sum(axis=1),1.,rtol=0,atol=1.e-10)
    jobs={};plan=[];seeds=c["seeds"]
    for name,u,t in folds(d,b,c):
        inner=[]
        # Hold out one primary source; remove every held-out system and superset too.
        for src,v in u.groupby("source_group"):
            r=u[np.asarray(split(u,v,c))==""]
            assert not any(block(r,v)) and not any(block(r,t))
            if len(r)<5:
                raise ValueError("Not enough eligible inner rows for k=5")
            key=tuple(r.obs_id)
            jobs.setdefault(key,set()).update([*v.obs_id,*t.obs_id])
            inner.append((src,key,list(v.obs_id)))
        assert len(inner)>1 and sorted(i for _,_,v in inner for i in v)==sorted(u.obs_id)
        plan.append((name,u,t,inner))
    # Cache base fits on identical ordered training IDs, no test or validation targets.
    batch=[(list(k),sorted(v)) for k,v in jobs.items()]
    print("Z23",len(batch),"unique inner training sets,",len(plan),"outer groups",flush=True)
    vals=Parallel(n_jobs=min(4,c["workers"]),backend="loky",verbose=5)(
        delayed(base_models)(x.loc[k].values,everything.loc[k].low.values,x.loc[v].values,seeds)
        for k,v in batch)
    cache={tuple(k):(v,o) for (k,v),(o,_) in zip(batch,vals)}
    trained={tuple(k):models for (k,v),(_,models) in zip(batch,vals)}
    tasks=[]
    forecasts=[];foldlog=[];oof=[];seedrows=[]
    for name,u,t,inner in plan:
        variant="blocked" if name=="blocked" else "strict"
        train_hash=digest("\n".join(f"{i}|{y:.17g}" for i,y in zip(u.obs_id,u.low)))
        pred=[];stack=[]
        for j,seed in enumerate(seeds):
            val=[];yy=[];errors=[];outs=[]
            for src,key,ids in inner:
                order,store=cache[key]
                ix={v:p for p,v in enumerate(order)}
                v=store[j,[ix[i] for i in ids],:]
                actual=everything.loc[ids].low.values
                val.append(v);yy.append(actual)
                errors.append(np.sqrt(np.mean((actual[:,None]-v)**2,axis=0)))
                outs.append(store[j,[ix[i] for i in t.obs_id],:])
                oof.extend((name,seed,src,i,*row) for i,row in zip(ids,v))
            # Eq. 2, normalized across folds (not the conflicting Appendix B expression).
            er=np.array(errors)
            weights=1.-np.divide(er,er.sum(axis=0),out=np.zeros_like(er),where=er.sum(axis=0)>0.)
            weights/=weights.sum(axis=0)
            meta=LinearRegression().fit(np.vstack(val),np.concatenate(yy))
            stack.append((weights,meta))
            q=(weights[:,None,:]*np.array(outs)).sum(axis=0)
            z=meta.predict(q)
            pred.append(z)
            seedrows.extend((name,seed,i,*row,p) for i,row,p in zip(t.obs_id,q,z))
            for (src,key,ids),err,wt in zip(inner,er,weights):
                foldlog.append((name,seed,src," ".join(key)," ".join(ids)," ".join(t.obs_id),
                                *err,*wt,meta.intercept_,*meta.coef_))
        mean=np.mean(pred,axis=0)
        if maps and variant=="strict":
            tasks.append((name,[trained[key] for _,key,_ in inner],stack,c["grids"],out,x.loc[t.obs_id].values,mean))
        sd=np.std(pred,axis=0)
        for i,row in enumerate(t.itertuples()):
            forecasts.append((c["snapshot"],name,row.obs_id,row.system,row.series_id,row.source_group,
                              "Z23_stack",variant,"mean3",mean[i],mean[i],mean[i],np.nan,"ok","",
                              train_hash,sd[i],len(u),row.panel))
    df=pd.DataFrame(forecasts,columns="snapshot fold obs_id system series source_group model_id variant seed raw_score score pred_mm p_ge5 status reason train_hash seed_sd n_train panel".split())
    assert np.isfinite(df.score).all() and len(df)==2*len(d)
    if maps:
        existing=out/"z23_predictions.csv"
        if existing.exists():
            old=read(existing)
            assert (old[["variant","obs_id"]].values==df[["variant","obs_id"]].values).all()
            np.testing.assert_allclose(old.score,df.score,rtol=1.e-14,atol=1.e-14)
        (out/"maps").mkdir(exist_ok=True)
        Parallel(n_jobs=min(4,c["workers"]),backend="loky",verbose=5)(delayed(surface)(*args) for args in tasks)
        if existing.exists():
            return
    ser=by_series(df,d.set_index("obs_id",drop=False),c)
    write(out/"z23_predictions.csv",df)
    write(out/"z23_by_series.csv",ser)
    write(out/"z23_summary.csv",summary(ser))
    write(out/"z23_oof.csv",pd.DataFrame(oof,columns="fold seed inner_source obs_id KNN XGB DNN".split()))
    write(out/"z23_seed.csv",pd.DataFrame(seedrows,columns="fold seed obs_id KNN XGB DNN pred_mm".split()))
    write(out/"z23_fits.csv",pd.DataFrame(foldlog,columns="fold seed inner_source train_ids validation_ids test_ids rmse_KNN rmse_XGB rmse_DNN w_KNN w_XGB w_DNN intercept b_KNN b_XGB b_DNN".split()))
    print(summary(ser)[["variant","systems","C","hit2","mae","rmse"]],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=P,required=True)
    parser.add_argument("--config",type=P,default=L/"config.json")
    parser.add_argument("--maps",action="store_true")
    a=parser.parse_args()
    run(js(a.config),a.out,maps=a.maps)
