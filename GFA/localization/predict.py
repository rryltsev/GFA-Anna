"""Физические карты, регрессия и правила выбора. Метки тестовых составов не используются."""
from common import (BASE, ZR, ELEMENTS, RUNS, XYZ, digest, read_json, write_json, save,
                    read, xy, mdf_series, opt, dist, tied, np, pd)
import bench, forest
from root_search import search

def candidates(raw):
    x=read('data/compositions.csv').rename(columns={'Zr':'a','M_at':'b','Al':'c','M':'system'})
    m=mdf_series(raw)
    x['formula']=[''.join(f'{a}{v:g}' for a,v in zip(ELEMENTS[s],z))
                  for s,z in zip(x.system,x[XYZ].values)]
    comb=pd.concat([x,m],ignore_index=True)
    assert comb.id.is_unique and len(comb)==56 and not comb.duplicated(['system',*XYZ]).any()
    assert np.allclose(comb[XYZ].sum(axis=1),100) and comb[XYZ].min().min()>0
    return comb

def rf_inputs(raw):
    rows=raw[['Composition','Reference']].copy()
    chem=rows.Composition.map(lambda t:frozenset(forest.parse(t)))
    excluded=rows.Reference.str.strip().str.lower().isin(forest.EXCLUDE)
    rows.insert(0,'row',rows.index)
    for strict in [False,True]:
        test=chem.map(lambda c:any((t<=c if strict else t==c) for t in forest.BLOCKED))
        rows['strict' if strict else 'base']=np.where(test,'chemistry',np.where(excluded,'doi','train'))
    save('rf_filter.csv',rows)
    fits={}
    for strict,n in [(False,825),(True,686)]:
        fit=forest.train(raw,strict)
        assert fit[2]['after_dedup']==n
        if not strict:
            assert [fit[2][k] for k in ['excluded_by_chem','excluded_by_doi_only','before_dedup']]==[35,118,845]
        fits[strict]=fit
    write_json('rf_training.json',{('strict' if s else 'base'):dict(stats=f[2],columns=f[1],
               params=f[0].get_params()) for s,f in fits.items()})
    return fits

def compute(reuse_roots=False):
    for name,h in read_json('protocol.json')['inputs_sha256'].items():
        if name.startswith('data/') and name not in ('data/compositions.csv','data/constants.json',
                                                   'data/published.csv','data/tabulated_indices.csv'):
            continue
        assert digest(name)==h,name
    if not reuse_roots:
        save('roots.csv',search())
    roots=read('roots.csv')
    raw=forest.get_data()
    points=candidates(raw)
    save('candidate_list.csv',points)
    fits=rf_inputs(raw)
    pub=read('data/published.csv')
    tab=read('data/tabulated_indices.csv').set_index('id')
    pred,scores,fields=[],[],{}
    for run,(table,n,strict) in RUNS.items():
        grid=bench.grid(n)
        assert len(grid)==(n-1)*(n-2)//2
        fields[f'grid_{n}']=grid
        for s,el in ELEMENTS.items():
            q=points[points.system==s]
            X=q[XYZ].to_numpy(float)
            key=dict(run=run,system=s,step=100/n,table=table)
            values=bench.maps(el,np.vstack([grid,X]),table)
            values['RF']=np.round(forest.predict(fits[strict],el,np.vstack([grid,X])),12)
            def save_scores(method,rule,cent,vec,sense='min'):
                if s=='Cu':
                    return
                costs=-vec if sense=='max' else vec
                assert np.isfinite(costs).all()
                for idx,v,y in zip(q.id,vec,costs):
                    scores.append(dict(**key,model=method,rule=rule,center=cent,id=idx,
                                       score=v,direction=sense,cost=y))
            def centers(method,Z,val,kind,family='',rank=None):
                Z=np.atleast_2d(Z)
                for j,z in enumerate(Z,1):
                    near=opt(dist(grid,z)) if kind in ['theta','published'] else [None]
                    for u in near:
                        node=grid[u] if u is not None else z
                        pred.append(dict(**key,model=method,kind=kind,status='ok',center=j,
                                 family=family,rank=rank,value=val,**xy(z),grid_a=node[0],
                                 grid_b=node[1],grid_c=node[2],shift=dist(z,node),
                                 weight=1/len(Z)/len(near)))
                    if rank is None or rank<=2:
                        save_scores(method,'center',j,dist(X,z))
                        if kind!='map':
                            save_scores(method,'direct',j,dist(X,z))
            for method,y in values.items():
                full,listed=y[:len(grid)],y[len(grid):]
                assert np.isfinite(full).all()
                fields[f'{run}_{s}_{method}']=full
                rf=method=='RF'
                ii=opt(-full if rf else full)
                centers(method,grid[ii],full[ii[0]],'map')
                save_scores(method,'direct',0,listed,'max' if rf else 'min')
            for p in pub[pub.M==s].itertuples():
                centers(f'{p.method}{p.rank}',[p.Zr,p.M_at,p.Al],p.PHSS,'published',p.family,p.rank)
            sub=roots[(roots.system==s)&(roots.table==table)&(roots.starts==20)&roots.valid&roots.success]
            if len(sub)==6:
                for p in sub.itertuples():
                    centers(f'Theta{int(p.rank)}',[p.a,p.b,p.c],p.p,'theta',p.family,int(p.rank))
            else:
                for rank in (1,2):
                    pred.append(dict(**key,model=f'Theta{rank}',kind='theta',status='rule_failed',rank=rank))
            pred.append(dict(**key,model='Random',kind='uniform_grid',status='ok',weight=1))
            if s=='Cu':
                continue
            for rule in ['direct','center']:
                save_scores('Random',rule,0,np.zeros(len(q)))
            med=dist(X[:,None,:],X[None,:,:]).sum(axis=1)
            ii=opt(med)
            centers('Medoid',X[ii],med[ii[0]],'medoid')
            if s in ('Ni','Co'):
                for col in ['Hmix','PHSS']:
                    save_scores(f'Table_{col}','direct',0,tab.loc[q.id,col].values)
    save('predictions.csv',pred)
    save('scores.csv',scores)
    np.savez_compressed(BASE/'maps.npz',**fields)
    sealed=['predictions.csv','scores.csv','roots.csv','candidate_list.csv','rf_filter.csv',
            'rf_training.json','maps.npz','protocol.json','predict.py','common.py','root_search.py','prepare.py']
    write_json('prediction_hashes.json',{name:digest(name) for name in sealed})
    print('predictions.csv  SHA-256',digest('predictions.csv'),flush=True)
