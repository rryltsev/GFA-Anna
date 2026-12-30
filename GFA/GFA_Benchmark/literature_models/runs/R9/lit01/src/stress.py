"""Frozen R9 leave-observations-out scenarios. No changes to records or input masks."""
from dataio import *
from predict import raw, static, calibrate
from metrics import metric, eps
from joblib import Parallel, delayed
from threadpoolctl import threadpool_limits
import xlit, extra


def _train(d, A, ids, systems, seeds):
    """Identical training IDs in identical order determine one reusable fit."""
    with threadpool_limits(1):
        u=d.loc[list(ids)]
        tr=raw(u)
        y=u.low.to_numpy()
        cal=calibrate(A.loc[list(ids)],u)
        xx=[xlit.fit(tr,y,seed,heats,only=xlit.MODELS) for seed in seeds]
        aux=[extra.fit(tr,y,seed,heats) for seed in seeds]
        all_pred={}
        for system in sorted(systems):
            # Predict once per required composition, regardless of later scoring masks.
            g=d[d.system==system]
            e=tuple(system.split("-"))
            x=g[XYZ].to_numpy()
            batches=[]
            for lit,other in zip(xx,aux):
                q=lit(e,x)
                q.update(other(e,x))
                batches.append(q)
            preds={k:np.mean([b[k] for b in batches],axis=0) for k in batches[0]}
            preds["Median"]=np.full(len(g),np.median(y))
            used={k:ids for k in preds}
            for k in xlit.MODELS:
                used[k]=tuple(u.obs_id.iloc[xx[0].used[k]])
            for k in preds:
                if k.endswith("_pruned"):
                    used[k]=tuple(u.obs_id.iloc[extra.pruned_indices(tr,e)])
            all_pred[system]=(pd.DataFrame(preds,index=g.obs_id),used)
        return cal,all_pred


def stress(c,out):
    """Compute R9 §9 sensitivity with model-specific refits and archival RF trees."""
    out=P(out)
    d=read(out/'labels.csv')
    d=d[d.panel=="R9"].copy()
    if c.get("new_csv") or c.get("source_aliases") or c.get("exclude_sources"):
        # The historical masks belong to the initial 120 records only.
        _,d,_=load(dict(c,new_csv=None,source_aliases={},exclude_sources=[]))
        c=dict(c,new_csv=None,source_aliases={},exclude_sources=[])
    d=d.set_index("obs_id",drop=False)
    masks=read(V/"stress_members.csv")
    ref=read(V/"stress.csv")
    archive=read(V/"stress_raw.csv")
    folds_ref=read(V/"stress_folds.csv")
    assert list(c["seeds"])==[20261228,20261229,20261230]
    assert len(masks)==13*120 and masks.case.nunique()==13 and len(folds_ref)==330
    assert set(masks.status)=={"kept","flag","below_minimum"}
    assert set(masks.obs_id)==set(d.index) and len(d)==120
    rf=archive.groupby(["case","obs_id"]).pred.mean()
    geo=js(out/"centres.json")
    A=pd.concat([pd.DataFrame(static(tuple(s.split("-")),g[XYZ].values,geo[s]),index=g.obs_id)
                 for s,g in d.groupby("system")])
    # These calibrations and raw scores use the same conventions as predict.calc.
    jobs={};work=[]
    for case,mask in masks.groupby("case",sort=False):
        assert mask.obs_id.is_unique and set(mask.obs_id)==set(d.index)
        assert list(d.loc[mask.obs_id].formula)==list(mask.formula)
        cur=eligible(d[d.obs_id.isin(mask.loc[mask.status=="kept","obs_id"])])
        for system,g in cur.groupby("system"):
            train=cur[np.asarray(split(cur,g,c))==""]
            ids=tuple(train.obs_id)
            h=digest("\n".join(ids))
            a=folds_ref[(folds_ref["case"]==case)&(folds_ref.test_system==system)]
            assert len(a)==3 and a.train_ID_hash.eq(h).all(),(case,system)
            assert a.n_test.eq(len(g)).all() and a.n_train.eq(len(train)).all()
            jobs.setdefault(ids,set()).add(system)
            work.append((case,system,ids,list(g.obs_id)))
    print("Stress:",len(work),"outer folds,",len(jobs),"unique training sets",flush=True)
    results=Parallel(n_jobs=min(4,c["workers"]),backend="loky",verbose=5)(
        delayed(_train)(d,A,ids,targets,c["seeds"]) for ids,targets in jobs.items())
    cache=dict(zip(jobs,results))
    logs=[];rows=[];by_system=[]
    for case,system,ids,test in work:
        g=d.loc[test]
        y=g.low.values
        cal,trained=cache[ids]
        fitted,used=trained[system]
        p=A.loc[test].copy()
        p[fitted.columns]=fitted.loc[test]
        for k,cse in [("RF",case),("RF_old","all")]:
            p[k]=10.**rf.loc[cse].loc[test].values
            used[k]=(ids if k=="RF" else next(z[2] for z in work if z[:2]==("all",system)))
        assert p.RF.notna().all()
        for k,col in p.items():
            v=col.values
            a,b=cal.get(k,(np.nan,np.nan))
            if k in used and k not in ("X21_C","X21_R") or k=="gamma3_clip":
                mm=v
            elif k=="gamma3":
                mm=1.006*v-.1746
            else:
                mm=a+b*v
            train=used.get(k,ids if k in cal else ())
            h=digest("\n".join(train)) if train else ""
            logs.append(dict(case=case,system=system,model_id=k,n_train=len(train),train_ID_hash=h,
                             train_ids=" ".join(train),test_ids=" ".join(test),a=a,b=b,
                             zero_slope=b==0.,refit=k!="RF_old" and bool(train)))
            rows.extend((case,system,i,k,q,r,h) for i,q,r in zip(test,v,mm))
            if np.isfinite(v).all():
                by_system.append(dict(case=case,system=system,source_group=g.source_group.iloc[0],
                                      model_id=k,**metric(y,v,eps(k,c),mm)))
    ts=pd.DataFrame(by_system)
    summary=ts.groupby(["case","model_id"],sort=False,as_index=False).agg({
        "system":"nunique","source_group":"nunique","n":"sum","pairs":"sum",
        **dict.fromkeys(["C","hit2","best2","regret2","mae","rmse","bias","medae","mae5"],"mean")
    }).rename(columns={"system":"systems","source_group":"sources"})
    summary["panel"]="R9"
    full=ref[ref.method=="H"].set_index("case")
    summary["full"]=summary.n.eq(summary.case.map(full.n))
    for row in ref.itertuples():
        k="H15" if row.method=="h15_core" else row.method
        q=summary.loc[(summary.case==row.case)&(summary.model_id==k)]
        assert len(q)==1
        for field in ["n","systems","pairs","sources","C","hit2"]:
            np.testing.assert_allclose(q[field].iloc[0],getattr(row,field),atol=1.e-12,rtol=0.,
                                       err_msg=str((row.case,k,field)))
    write(out/"sensitivity.csv",summary)
    write(out/"stress_by_system.csv",ts)
    write(out/"stress_fits.csv",logs)
    write(out/"stress_predictions.csv",pd.DataFrame(rows,columns="case system obs_id model_id score pred_mm train_ID_hash".split()))
    print("Stress verified",len(ref),"reference rows,",len(summary),"reported",flush=True)


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=P,required=True)
    ap.add_argument("--config",type=P,default=L/"config.json")
    args=ap.parse_args()
    stress(js(args.config),args.out)
