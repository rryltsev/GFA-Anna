"""Perturbation and segregation audit on every system and the all-panel holdout."""
from fit import *
from itertools import permutations
def run(base,out,work):
    work.mkdir(exist_ok=True,parents=True)
    java=compile_weka();c=js(base/'config.json');d=read(base/'labels.csv');b=read(base/'training_blocked.csv')
    pool=readpool(out/'pool/pool.csv')
    disjoint(pool,pd.concat([d,b]))
    assert not set(pool.source_group).intersection(c['exclude_sources'])
    log=read(out/'pool/filter_log.csv',keep_default_na=False)
    picked=log[log.accepted]
    assert len(picked)==len(pool)and picked['labels'].eq('').all()and picked['training_blocked'].eq('').all()
    assert not picked.key.duplicated().any()and set(picked.key)==set(pool.key)
    assert all(len(set(k.split()))==1 for k in picked.linked_sources)
    X=read(out/'features.csv').set_index('obs_id');g=read(out/'gfa_seeds.csv')
    idv=X.index[::-1]; maxdelta=0.
    joint=pd.concat([d,b]).drop_duplicates('obs_id')
    for name,t in joint.groupby('system'):
        fr=t[XYZ].values;ref=X.loc[t.obs_id].values
        for ix in permutations(range(3)):
            x=mesh.features('-'.join(name.split('-')[i] for i in ix),fr[::-1][:,ix])[::-1]
            delta=np.max(abs(ref-x));maxdelta=max(delta,maxdelta)
            np.testing.assert_allclose(ref,x,rtol=1e-10,atol=1e-9)
    jobs=[];tests=[];order=SEEDS[0]
    with np.load(out/'gfa_matrix.npz',allow_pickle=False) as m:
        gx=m['X'];assert list(m['obs_id'])==pool.obs_id.tolist()and list(m['columns'])==G_NAMES
    y=pool.gfa.map(dict(zip(LABELS,range(3)))).values
    assert fingerprint(pool.obs_id,gx,y)==js(out/'environment/fits.json')['classifier_train_hash']
    matrix(work/'ext',gx,y);matrix(work/'eval',X.loc[idv].values[:,GIDX])
    jobs.append(('G',order,work/'ext',work/'eval',work/'g.bin',work/'g.out'))
    g=g[g.seed==order].set_index('obs_id')
    pr=g.loc[X.index,['p_BMG','p_Ribbon','p_None']].values;xx=np.c_[X.values,pr.argmax(1),pr]
    seeds=read(out/'ward_seeds.csv');fits=read(out/'fit_models.csv');index=read(out/'training_index.csv')
    for fold,u,t in folds(d,b,c):
        table=d if fold!='blocked'else b
        refs=set(t.source_group)
        assert set(t.obs_id).isdisjoint(u.obs_id) and refs.isdisjoint(u.source_group)
        assert set(t.key).isdisjoint(u.key)
        for s in t.system.unique():
            assert not any(set(s.split('-'))<=set(v.split('-'))for v in u.system.unique())
        # Change held-out labels before running the same selectors and refitting on train IDs.
        temp=d.iloc[::-1].copy();m=temp.obs_id.isin(t.obs_id)
        for col in ['Dmm','low','high']:temp.loc[m,col]=np.arange(sum(m),dtype=float)+10000.
        _,u2,v=next(a for a in folds(temp,b.iloc[::-1],c)if a[0]==fold)
        assert set(v.obs_id)==set(t.obs_id)and (v.low>=10000).all()
        u2=u2.sort_values('obs_id')
        assert u2.obs_id.tolist()==sorted(u.obs_id)
        assert all(i.split()==u2.obs_id.tolist()for i in index[(index.fold==fold)&(index.model_id!=GFA)].train_ids)
        # Check unrelated row identifiers representing the same source, system, a superset, or a duplicate.
        fake=pd.concat([u.iloc[[0]]]*4,ignore_index=True).copy()
        fake['obs_id']=['probe'+str(i)for i in range(4)]
        sample=t.iloc[0];fake.loc[0,'source_group']=sample.source_group;fake.loc[1,'system']=sample.system
        extra=next(e for e in ['Zr','Nb','Ni','Fe']if e not in sample.system.split('-'))
        fake.loc[2,'system']=sample.system+'-'+extra;fake.loc[3,'key']=sample.key
        blocked=split(fake,v,c)
        assert all(tag in reason for tag,reason in zip(['source','system_or_superset','system_or_superset','duplicate'],blocked))
        fv=xx[X.index.get_indexer(v.obs_id)]
        train=xx[X.index.get_indexer(u2.obs_id)]
        assert len(fits[fits.fold==fold])==7
        h=fingerprint(u2.obs_id,train,u2.low)
        assert h==fits[(fits.fold==fold)&(fits.model_id==MAIN)&(fits.seed==order)].inputs_hash.item()
        matrix(work/(fold+'.train'),train,u2.low.values);matrix(work/(fold+'.test'),fv)
        jobs.append(('R',order,work/(fold+'.train'),work/(fold+'.test'),work/(fold+'.bin'),work/(fold+'.out')))
        tests.append((fold,v))
    invoke(java,work,jobs)
    np.testing.assert_array_equal(predict(work/'g.out',len(idv)),pr[::-1])
    assert sha(work/'g.bin')==sha(out/f'models/g{order}.bin')
    checks=[]
    for fold,t in tests:
        res=predict(work/(fold+'.out'),len(t))[:,0]
        orig=seeds[(seeds.fold==fold)&(seeds.seed==order)&(seeds.model_id==MAIN)].set_index('obs_id').loc[t.obs_id,'score'].values
        np.testing.assert_array_equal(res,orig)
        assert sha(work/(fold+'.bin'))==sha(out/f'models/{fold}_{MAIN}_{order}.bin')
        checks.append(dict(fold=fold,n=len(t),seed=order,labels_changed=len(t),reversed_order=True,max_abs=float(abs(res-orig).max()),
                           identical_forest=True,probes_rejected=4))
    write(out/'environment/leakage.csv',checks)
    dump(out/'environment/leakage.json',dict(passed=True,folds=len(tests),element_permutations=6,max_abs_feature_permutation=maxdelta,
         gfa_holdout_matches=0,gfa_identical_forest=True,gfa_held_out=len(d)+len(b),excluded_challenges=len(tests)*4))
    print('PASS',len(tests),'folds, feature permutation max delta',maxdelta)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key in ['base','out','work']:p.add_argument('--'+key,type=P,required=True)
    run(**vars(p.parse_args()))
