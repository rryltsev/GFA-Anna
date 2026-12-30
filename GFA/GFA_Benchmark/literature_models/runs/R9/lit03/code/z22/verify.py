"""Reload all safe NPZ weights. Independently test membership, stability, and predictions."""
import argparse
from itertools import combinations
from pathlib import Path
import json
from zhang import (torch, pd, np, net, prepare, check_example, fit, design, infer,
                   encode, SEEDS, EPOCHS, ELEMENTS, XYZ)
from train import read, write, sha


def load(path,device):
    model=net()
    with np.load(path,allow_pickle=False) as w:
        model.load_state_dict({k:torch.tensor(w[k]) for k in w.files},strict=True)
    return model.eval().to(device)


def series_scores(y,v):
    # Count unequal pairs and explicitly enumerate all admissible top-two selections.
    score=[]
    for i,j in combinations(range(len(y)),2):
        if y[i]==y[j]:
            continue
        score.append(.5 if abs(v[i]-v[j])<=1.e-9 else float((y[i]>y[j])==(v[i]>v[j])))
    cut=sorted(v)[-2]
    fixed=np.nonzero(v>cut+1.e-9)[0].tolist()
    ties=np.nonzero(abs(v-cut)<=1.e-9)[0].tolist()
    hits=[max(y[fixed+list(pair)])==max(y) for pair in combinations(ties,2-len(fixed))]
    return dict(C=np.mean(score) if score else np.nan,hit2=np.mean(hits),mae=np.mean(abs(y-v)))


def stability(s,d,out):
    s=s.copy()
    s['variant']=np.where(s.fold.eq('blocked'),'blocked','strict')
    panel=[]
    for (k,var),g in s.groupby(['model_id','variant']):
        z=g.pivot(index='obs_id',columns='seed',values='pred_mm').loc[d.index,list(SEEDS)]
        assert z.notna().sum(axis=1).isin([0,3]).all()
        for name,pred in [*( (str(seed),z[seed]) for seed in SEEDS ),('mean3',z.mean(axis=1))]:
            for series,t in d.groupby('series_id'):
                a=pred.loc[t.index].to_numpy()
                if np.isfinite(a).all():
                    panel.append(dict(model_id=k,variant=var,seed=name,series=series,system=t.system.iloc[0],
                                  source=t.source_group.iloc[0],mean_seed_sd=z.loc[t.index].std(axis=1,ddof=0).mean(),
                                  **series_scores(t.low.to_numpy(),a)))
    f=pd.DataFrame(panel)
    write(out/'stability_series.csv',f)
    values=[]
    for (k,var,seed),g in f.groupby(['model_id','variant','seed']):
        tests=[('none','',g)]
        if seed=='mean3':
            for field in ['source','system']:
                tests.extend((field,val,g[g[field]!=val]) for val in sorted(g[field].unique()))
        for field,val,t in tests:
            metrics=t.groupby('system')[['C','hit2','mae','mean_seed_sd']].mean()
            values.append(dict(model_id=k,variant=var,seed=seed,omit=field,removed=val,systems=len(metrics),
                               **metrics.mean().to_dict()))
    write(out/'stability.csv',values)
    print(pd.DataFrame(values).query("omit=='none'").to_string(index=False))


def run(base,out,repeat):
    prepare()
    manifest=json.loads((out/'manifest.json').read_text(encoding='utf-8'))
    for file,checksum in manifest['files'].items():
        assert sha(Path(file).read_bytes())==checksum
    device=manifest['device']
    for k,v in check_example().items():
        assert manifest[k]==v
    d=read(base/'labels.csv')
    b=read(base/'training_blocked.csv')
    logs=pd.read_csv(out/'fits.csv',float_precision='round_trip')
    p=pd.read_csv(out/'seeds.csv',float_precision='round_trip',dtype={'obs_id':str})
    reasons=pd.read_csv(out/'excluded.csv',dtype={'obs_id':str})
    assert set(logs.model_id)==set(p.model_id)==set(manifest['variants'])
    assert not logs.duplicated(['fold','seed','model_id']).any()
    assert not p.duplicated(['fold','obs_id','seed','model_id']).any()
    assert len(p)==len(d)*len(SEEDS)*2*len(manifest['variants'])
    assert set(logs.fold)==set(d.system)|{'blocked'}
    assert len(logs)==(d.system.nunique()+1)*len(SEEDS)*len(manifest['variants'])
    assert p.status.eq('ok').equals(p.pred_mm.notna())
    assert set(p.status)<=set(['ok','missing'])
    assert p[p.status=='missing'].reason.eq('outside_H_Fm').all()
    n_maps=n_pred=compared=0
    maxdelta=0.
    repeated=[]
    maps=pd.read_csv(out/'maps.csv') if manifest['map_files'] else pd.DataFrame()
    for (fold,k),g in logs.groupby(['fold','model_id']):
        block=fold=='blocked'
        pool=b if block else d
        t=d if block else d.loc[d.system==fold]
        spec=read(base/'splits'/(fold+'.csv'))
        assert set(spec.index[spec.role=='test'])==set(t.index)
        a=pool.loc[spec.index[spec.role=='train']]
        conflict=set(a.groupby('key').low.nunique().loc[lambda x:x>1].index)
        valid=a.loc[~a.key.isin(conflict) & ~a.key.duplicated() & a.system.map(lambda s:set(s.split('-'))<=set(ELEMENTS))]
        if k=='Z22_CNN':
            valid=valid.loc[valid.low>=1.]
        drop=set(a.index)-set(valid.index)
        assert drop==set(reasons.loc[(reasons.fold==fold)&(reasons.model_id==k),'obs_id'])
        for vec in (valid.index,valid.key,valid.source_group):
            test=t.index if vec is valid.index else t[vec.name]
            assert set(vec).isdisjoint(test)
        assert all(not set(t1.split('-')).issubset(t2.split('-')) for t1 in t.system.unique() for t2 in valid.system.unique())
        assert set(g.seed)==set(SEEDS)
        states=[]
        for row in g.sort_values('seed').itertuples():
            assert valid.index.tolist()==row.train_ids.split()
            assert row.train_hash==sha('\n'.join(valid.index).encode())
            assert (len(valid),len(drop),len(t),len(a))==(row.n_train,row.excluded,row.n_test,row.n_before)
            path=out/'weights'/(row.fit_key+'.npz')
            assert sha(path.read_bytes())==row.weights_hash
            model=load(path,device)
            states.append(model)
            mae=np.abs(infer(model,design(valid),device)-valid.low.to_numpy()).mean()
            np.testing.assert_allclose(mae,row.train_mae,rtol=1.e-12,atol=1.e-12)
            if repeat and row.seed==SEEDS[0] and k=='Z22_CNN' and fold in (min(d.system),'blocked'):
                # PyTorch eager training vs optional CUDA graph replay. No test labels.
                replay,_=fit(design(valid),valid.low.to_numpy(),row.seed,device,epochs=EPOCHS,graph=False)
                delta=max((x-y).abs().max().item() for x,y in zip(model.parameters(),replay.parameters()))
                assert delta==0.,(fold,delta)
                repeated.append(dict(fold=fold,seed=row.seed,max_parameter_difference=delta))
            q=p[(p.model_id==k)&(p.seed==row.seed)&(p.fold==fold)].set_index('obs_id')
            assert set(q.index)==set(t.index)
            for system,subset in t.groupby('system'):
                z=q.loc[subset.index]
                n_pred+=len(z)
                if not set(system.split('-'))<=set(ELEMENTS):
                    assert z.status.eq('missing').all()
                    continue
                assert z.status.eq('ok').all()
                x=design(subset)
                pred=infer(model,x,device)
                np.testing.assert_array_equal(pred,z.pred_mm.to_numpy())
                alt=infer(model,x[::-1].copy(),device)[::-1]
                maxdelta=max(maxdelta,float(abs(pred-alt).max()))
                np.testing.assert_allclose(alt,pred,rtol=1.e-5,atol=1.e-5)
                compared+=len(z)
        if block or maps.empty:
            continue
        for n in (100,200,400):
            filename=f'{fold}_{n}.npz'
            with np.load(base/'maps'/filename,allow_pickle=False) as z:
                x=z['fractions']
            with np.load(out/'maps'/filename,allow_pickle=False) as z:
                pred=z[k]
            item=maps.loc[maps.model_id.eq(k)&maps.system.eq(fold)&maps.cells.eq(n*n)].squeeze()
            assert sha(x.tobytes())==item.fractions_sha256 and sha(pred.tobytes())==item.scores_sha256
            assert len(pred)==n*n
            if set(fold.split('-'))<=set(ELEMENTS):
                xx=encode(fold.split('-'),x)
                replay=sum(infer(model,xx,device) for model in states)/len(states)
                np.testing.assert_array_equal(replay,pred)
            else:
                assert np.isnan(pred).all()
            n_maps+=1
    assert n_pred==len(p)
    assert n_maps==manifest['map_files']*len(manifest['variants'])
    if 'Z22_all' in manifest['variants']:
        for fold,t in logs.groupby('fold'):
            if not t.excluded.sum():
                assert t.groupby('seed').fit_key.nunique().eq(1).all()
    stability(p,d,out)
    result=dict(passed=True,seed_rows=n_pred,finite=compared,map_arrays=n_maps,train_lists=len(logs),
                distinct_fits=logs.fit_key.nunique(),distinct_removed_obs=reasons.obs_id.nunique(),
                max_reorder_difference=maxdelta,eager_refits=repeated)
    (out/'checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--repeat',action='store_true')
    args=parser.parse_args()
    run(args.base,args.out,args.repeat)
