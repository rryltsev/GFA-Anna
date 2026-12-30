"""Validate the group structure, numeric proofs and a repeated outer model."""
from train import *
import json
from hagc import Prior


def checks(base,out,repeat):
    seeds=pd.read_csv(out/'seeds.csv')
    details=pd.read_csv(out/'fits.csv')
    oof=pd.read_csv(out/'oof.csv')
    data=pd.concat([pd.read_csv(base/n) for n in ('labels.csv','training_blocked.csv')]).set_index('obs_id')
    assert not seeds.duplicated(['fold','model_id','obs_id','seed']).any()
    assert np.isfinite(seeds.pred_mm).all() and seeds.status.eq('ok').all()
    keys=['fold','seed','stage']
    assert not details.duplicated(keys).any()
    seen=set()
    for name,df in details.groupby(['fold','seed']):
        fold,seed=name
        split=pd.read_csv(base/'splits'/(fold+'.csv'))
        outer_train=set(split.loc[split.role.eq('train'),'obs_id'])
        outer_test=set(split.loc[split.role.eq('test'),'obs_id'])
        subset=seeds[(seeds.fold==fold)&(seeds.seed==seed)]
        left=oof[(oof.fold==fold)&(oof.seed==seed)]
        assert len(df)==4 and len(left)==len(outer_train) and set(left.obs_id)==outer_train
        assert set(subset.model_id)==set(IDS)
        assert all(set(sub.obs_id)==outer_test for _,sub in subset.groupby('model_id'))
        assert np.allclose(left.pred_raw_mm+left.residual_mm,data.loc[left.obs_id].low,atol=1e-5)
        for d in df.itertuples():
            train=d.gradient_ids.split('|')
            val=d.validation_ids.split('|')
            test=d.eval_ids.split('|')
            a,b,c=[data.loc[ids] for ids in [train,val,test]]
            separate(a,b)
            separate(b,c)
            separate(a,c)
            assert digest(sorted(train+val))==d.train_hash
            prior=Prior([s.split('-') for s in a.system])
            assert tuple(d.prior_elements.split('|'))==prior.symbols and abs(prior.tau-d.tau)<1e-7
            if d.stage=='outer':
                assert set(train+val)==outer_train and set(test)==outer_test
            else:
                assert set(train+val+test)==outer_train
                assert set(left.loc[left.part.eq(int(d.stage[-1])),'obs_id'])==set(test)
            seen.add((d.train_hash,seed))
    assert len(list((out/'trained').glob('*.npz')))>=len(seen)
    counts=[]
    for fold in sorted(set(seeds.fold)-{'blocked'}):
        for n in [100,200,400]:
            path=f'{fold}_{n}.npz'
            with np.load(out/'maps'/path) as z,np.load(base/'maps'/path) as orig:
                assert set(z.files)==set(IDS)
                counts.append(len(orig['fractions']))
                assert all(z[k].shape==(counts[-1],) and np.isfinite(z[k]).all() for k in IDS)
    toy=Prior([('Cu','Mg','Zn'),('Cu','La','Ni'),('Ag','La','Ni'),('Ag','La','Ni')])
    assert toy.pmi[toy.order['Mg'],toy.order['La']]==0
    assert abs(toy.pmi[toy.order['Mg'],toy.order['Zn']]-np.log(4))<1e-6
    _,_,_,edge=toy.pair_tables(('Cu','Mg','Yb'))
    assert not edge[2,:,7].any()
    batch=toy.transform(('Cu','Mg','Yb'),np.array([[.3,.5,.2],[.4,.25,.35]]))
    assert np.array_equal(batch[2],batch[2].transpose(0,2,1))
    assert np.allclose(batch[0][:,:,-1].sum(1),1.)
    assert np.allclose(batch[-1][:,1],batch[2].sum((1,2))-3)
    result=dict(network_count=len(seen),seed_rows=len(seeds),oof_rows=len(oof),maps=len(counts),
                pixels_per_model=sum(counts),train_val_test_disjoint=True,pmi_unobserved=0,
                pmi_unseen=0,pmi_toy_Mg_Zn=float(toy.pmi[toy.order['Mg'],toy.order['Zn']]))
    if repeat:
        fold=next(f for f in sorted(seeds.fold.unique()) if f!='blocked')
        split=pd.read_csv(base/'splits'/(fold+'.csv'))
        a=data.loc[sorted(split.loc[split.role=='train','obs_id'])]
        b=data.loc[split.loc[split.role=='test','obs_id']]
        prior,net,diag=network(a,SEEDS[0])
        y,_=encode(net,graphs(prior,b))
        expected=seeds[(seeds.fold==fold)&(seeds.model_id==IDS[0])&(seeds.seed==SEEDS[0])]
        diff=np.abs(np.logaddexp(0.,y)-expected.set_index('obs_id').loc[b.index].pred_mm)
        assert diff.max()<1e-5
        result.update(repeat_fold=fold,repeat_max_error_mm=float(diff.max()))
        path=f'{fold}_100.npz'
        with np.load(base/'maps'/path) as z:
            fractions=z['fractions']
        with np.load(out/'maps'/path) as z:
            stored=np.column_stack([z[k] for k in IDS])
        def read_fit(rows,seed):
            return from_saved(saved_network(rows,seed,out/'trained',True),rows)[:2]
        repeated=[]
        for seed in SEEDS:
            xs=[]
            rs=[]
            for fit,valid in inner_splits(a):
                local,nn=read_fit(fit,seed)
                d,x=encode(nn,graphs(local,valid))
                xs.extend(x)
                rs.extend(valid.low.to_numpy()-d)
            booster=corrector(np.stack(xs),np.asarray(rs),seed)
            local,nn=read_fit(a,seed)
            features=local.transform(tuple(fold.split('-')),fractions)
            repeated.append(estimate(nn,booster,features)[0])
        err=np.abs(np.mean(repeated,axis=0,dtype=float)-stored)
        result.update(map_cpu_repeat_n=len(fractions),
                      map_cpu_repeat_max_mm=dict(zip(IDS,err.max(0).tolist())))
    print(result)
    (out/'checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--repeat',action='store_true')
    checks(**vars(parser.parse_args()))
