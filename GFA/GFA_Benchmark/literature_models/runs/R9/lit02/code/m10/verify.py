"""Verify M10 under fixed splits, without feeding measured test diameters to the predictors."""
from train import (argparse, Path, np, pd, torch, json, SEEDS, DPN_ID, RF_ID,
                   read, save, sha, design, encode, estimator, infer, exclude, partition,
                   optimize, reload_model, FRACTIONS, threadpool_limits)
from metrics import metric


def verify(base,out,maps,refit):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    recipe=json.loads((out/"recipe.json").read_text(encoding="utf8"))
    vocab=recipe["vocabulary"]
    device=recipe["device"]
    labels=read(base/"labels.csv")
    pool=pd.concat([labels,read(base/"training_blocked.csv")],ignore_index=True)
    seeds=read(out/"seeds.csv")
    fits=read(out/"fits.csv")
    assert seeds.status.eq("ok").all() and set(seeds.seed)==set(SEEDS)
    assert len(seeds)==len(labels)*len(SEEDS)*4
    assert not seeds.duplicated(["fold","obs_id","seed","model_id"]).any()
    checks=[]
    rows=[]
    models={}
    for fold in sorted(labels.system.unique())+["blocked"]:
        test=labels if fold=="blocked" else labels[labels.system==fold]
        spec=read(base/"splits"/(fold+".csv"))
        # Perturb labels for all and only the current test; restore training order from its manifest.
        poisoned=pool.copy().sample(frac=1,random_state=43).set_index("obs_id")
        poisoned.loc[test.obs_id,"low"]=-9876.5
        poisoned.loc[test.obs_id,"high"]=-9876.5
        u=poisoned.loc[spec.loc[spec.role=="train","obs_id"]]
        t=poisoned[poisoned.index.isin(test.obs_id)]
        assert len(exclude(u,t))==len(u) and (u.low>0.).all()
        planted=u.iloc[:3].copy()
        planted.loc[planted.index[0],"source_group"]=t.source_group.iloc[0]
        planted.loc[planted.index[1],"system"]=t.system.iloc[0]+"-Xe"
        planted.loc[planted.index[2],"key"]=t.key.iloc[0]
        assert exclude(planted,t).empty
        x=design(u[["system",*FRACTIONS]],vocab)
        z=design(t[["system",*FRACTIONS]],vocab)
        y=u.low.values
        train_hash=sha("\n".join(f"{i}|{j:.17g}" for i,j in zip(u.index,y)).encode())
        # Test rows never occur in either fitting or validation lists.
        src,inner,val=partition(u)
        assert not set(t.index)&set(inner+val)
        assert len(exclude(u.loc[inner],u.loc[val]))==len(inner)
        a=u.index.get_indexer(inner)
        b=u.index.get_indexer(val)
        current=[]
        for seed in SEEDS:
            rec=fits[(fits.fold==fold)&(fits.seed==seed)&(fits.model_id==DPN_ID)]
            assert rec.train_hash.eq(train_hash).all() and rec.train_ids.eq(" ".join(u.index)).all()
            assert rec.validation_ids.eq(" ".join(val)).all() and rec.inner_train_ids.eq(" ".join(inner)).all()
            assert rec.validation_source.eq(src).all()
            assert rec.weights.nunique()==1
            row=rec.iloc[0]
            path=out/"weights"/row.weights
            assert sha(path.read_bytes())==row.sha256
            if row.weights not in models:
                if refit:
                    _,n,_,curve=optimize(vocab,x[a],y[a],seed,device,(x[b],y[b]))
                    assert n==row.best_epoch and len(curve)==row.stopped_epoch
                    model,*_=optimize(vocab,x,y,seed,device,epochs=n)
                    with np.load(path,allow_pickle=False) as saved:
                        for k,w in model.state_dict().items():
                            np.testing.assert_allclose(w.detach().cpu().numpy(),saved[k],rtol=1.e-6,atol=1.e-6)
                else:
                    model=reload_model(path,vocab,device)
                forest=estimator(seed).fit(x,y)
                models[row.weights]=(model,forest)
            network,forest=models[row.weights]
            current.append((network,forest))
            for k,p in [(DPN_ID,infer(network,z,device)),(RF_ID,forest.predict(z))]:
                saved=seeds[(seeds.fold==fold)&(seeds.seed==seed)&(seeds.model_id==k)]
                expected=saved.set_index("obs_id").loc[t.index,"pred_mm"].values
                np.testing.assert_allclose(expected,p,atol=2.e-5,rtol=1.e-6)
                checks.append(dict(fold=fold,model_id=k,seed=seed,
                                   check="retrain" if refit or k==RF_ID else "weight_replay",
                                   n=len(p),max_abs_mm=abs(expected-p).max(),status="ok"))
        if maps and fold!="blocked":
            for n in (100,200,400):
                name=f"{fold}_{n}.npz"
                ix=np.linspace(0,n*n-1,17).astype(int)
                with np.load(base/"maps"/name,allow_pickle=False) as orig:
                    grid=orig["fractions"][ix]
                q=encode(fold.split("-")[::-1],grid[:,::-1],vocab)
                with np.load(out/"maps"/name,allow_pickle=False) as saved:
                    assert DPN_ID in saved.files
                    for k in saved.files:
                        assert saved[k].shape==(n*n,) and np.isfinite(saved[k]).all()
                        expected=saved[k][ix]
                        pred=np.mean([infer(d,q,device) if k==DPN_ID else f.predict(q) for d,f in current],axis=0)
                        np.testing.assert_allclose(expected,pred,atol=3.e-5,rtol=1.e-6)
                        checks.append(dict(fold=fold,model_id=k,seed="mean3",check=f"grid_{n}",
                                           n=len(ix),max_abs_mm=abs(expected-pred).max(),status="ok"))
        for k in (DPN_ID,RF_ID):
            df=seeds[(seeds.fold==fold)&(seeds.model_id==k)].pivot(index="obs_id",columns="seed",values="pred_mm")
            df["mean3"]=df.mean(axis=1)
            for (sy,sid),group in test.groupby(["system","series_id"]):
                for seed in df:
                    p=df.loc[group.obs_id,seed].values
                    value=metric(group.low.values,p,1.e-9,p)
                    rows.append(dict(variant="blocked" if fold=="blocked" else "strict",
                                     system=sy,model_id=k,seed=str(seed),series=sid,**value))
    save(out/"replay.csv",checks)
    save(out/"by_series.csv",rows)
    keys=["variant","model_id","seed"]
    agg=pd.DataFrame(rows).groupby(keys+["system"])[["C","hit2","regret2","mae","rmse","bias"]].mean().groupby(keys).mean().reset_index()
    save(out/"summary.csv",agg)
    print(agg[agg.seed=="mean3"].to_string(index=False))
    print(len(checks),"checks passed",max(r["max_abs_mm"] for r in checks))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--base",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--maps",action="store_true")
    ap.add_argument("--refit",action="store_true")
    args=ap.parse_args()
    with threadpool_limits(1):
        verify(args.base,args.out,args.maps,args.refit)
