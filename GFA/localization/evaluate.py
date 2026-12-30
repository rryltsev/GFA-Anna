"""Оценка с проверкой сохранённых прогнозов. Не импортирует модули моделей."""
from itertools import product,combinations
from math import comb,fsum
from collections import defaultdict
from common import (BASE, XYZ, ZR, RUNS, digest, read_json, save, read,
                    dist, opt, tied, list_at, np, pd)
from audit import audit

def location(truth):
    predictions=read('predictions.csv')
    rows,delta=[],[]
    with np.load(BASE/'maps.npz') as maps:
        grids={n:maps[f'grid_{n}'] for n in [100,200]}
    for (run,s,model),g in predictions.groupby(['run','system','model'],sort=False):
        if model=='Medoid':
            continue
        sub=truth[(truth.system==s)&truth.best]
        refs={sub.series.iat[0]:sub[XYZ].values}
        if s=='Co':
            refs['Wada2009']=np.array([[56.,28.,16.]])
        for series,B in refs.items():
            key=dict(task='A',run=run,system=s,series=series,model=model)
            if not g.status.eq('ok').all():
                rows.append(dict(**key,status='failed'))
                continue
            out={}
            for space,cols in [('grid',['grid_'+a for a in XYZ]),('raw',XYZ)]:
                if model=='Random':
                    grid=grids[RUNS[run][1]]
                    out[space]=dist(grid[:,None,:],B).min(axis=1).mean()
                    continue
                assert np.isclose(g.weight.sum(),1)
                d=0.
                for z,w in zip(g[cols].values,g.weight):
                    errors=dist(z,B)
                    assert np.allclose(errors,np.max(np.abs(z-B),axis=1))
                    d+=w*min(errors)
                    for k in opt(errors):
                        delta.append(dict(**key,space=space,weight=w,point=list_at(z),best=list_at(B[k]),
                                          da=z[0]-B[k,0],db=z[1]-B[k,1],dc=z[2]-B[k,2],d=errors[k]))
                out[space]=d
            rows.append(dict(**key,status='ok',d=out['grid'],d_raw=out['raw']))
    save('nearest.csv',delta)
    frame=pd.DataFrame(rows)
    return frame

def summarize(frame):
    main=frame[frame.system.isin(ZR)&frame.series.ne('Wada2009')]
    means=[]
    for (run,m),sub in main.groupby(['run','model'],sort=False):
        g=sub.set_index('system').reindex(ZR)
        n=g.d.notna().sum()
        means.append(dict(run=run,model=m,n_ok=n,**g.d.to_dict(),mean_d=g.d.mean() if n==3 else np.nan,
                          **{s+'_raw':v for s,v in g.d_raw.items()},mean_raw=g.d_raw.mean() if n==3 else np.nan))
    save('location_summary.csv',means)
    contrasts=[]
    comparators=['H','P_HS','P_HSS','Rc','RF','Random','Toop2','Theta2']
    pairs=[('Theta2','P_HSS'),('Theta2','Theta1'),('Gallego2','Gallego1'),
           ('Toop2','Toop1')]+[('Gallego2',m) for m in comparators]
    for x,y in pairs:
        for v in ['d','d_raw']:
            records=[]
            for run in RUNS:
                f=main[main.run==run].pivot(index='system',columns='model',values=v).reindex(ZR)
                d=f[x]-f[y]
                n=int(d.notna().sum())
                records.append(dict(left=x,right=y,metric=v,run=run,**d.to_dict(),n_paired=n,
                                    wins=(d<0).sum(),mean_delta=d.mean() if n==3 else np.nan))
            ok=records[0]['wins']>=2 and all(r['mean_delta']<0 for r in records[:3])
            for r in records:
                contrasts.append(dict(**r,passes_base_fine_takeuchi=bool(ok)))
    save('contrasts.csv',contrasts)
    wada=frame[frame.system=='Co'].pivot(index=['run','model'],columns='series',values=['d','d_raw'])
    wada.columns=['_'.join(c) for c in wada.columns]
    wada['shift_d']=wada.d_Wada2009-wada.d_Yu2018
    save('wada.csv',wada.reset_index())
    base=main[main.run=='base'].pivot(index='system',columns='model',values='d').reindex(ZR)
    np.testing.assert_allclose(base.Gallego2,[3,0,9])
    np.testing.assert_allclose(base.Toop2,[5,3,8])
    ranks,draws,summary=[],[],[]
    for method in ['Gallego','Toop','Theta']:
        cols=[method+str(n) for n in range(1,7)]
        if not set(cols)<=set(base) or base[cols].isna().any().any():
            continue
        a=base[cols].values
        for s,z in zip(ZR,a):
            for j,q in enumerate(z,1):
                ranks.append(dict(method=method,system=s,rank=j,d=q,
                          position=1+int(((z<q)&~tied(z,q)).sum()),tie_count=tied(z,q).sum(),best_d=min(z)))
        sims=[]
        for shift in product(range(6),repeat=3):
            avg=np.mean(a[np.arange(3),shift])
            sims.append(avg)
            draws.append(dict(method=method,**dict(zip(ZR,np.array(shift)+1)),mean_d=avg))
        for j in [0,1]:
            v=a[:,j].mean()
            summary.append(dict(method=method,rank=j+1,mean_d=v,oracle=min(sims),random_mean=np.mean(sims),
                                n=len(sims),n_better=sum(t<v-1e-10 for t in sims),n_as_good=sum(t<=v+1e-10 for t in sims)))
    save('rank_positions.csv',ranks)
    save('rank_draws.csv',draws)
    save('rank_summary.csv',summary)

def boundary(cost,k):
    v=np.sort(cost)[k-1]
    same=tied(cost,v)
    forced=np.flatnonzero((cost<v)&~same)
    fringe=np.flatnonzero(same)
    return [(*forced,*choice) for choice in combinations(fringe,k-len(forced))]

def fmt(x):
    return f'{x:.9g}'

def interval(a,b,lo=False,hi=False):
    if abs(b-a)<1e-10:
        return fmt(a)
    return ('(' if lo else '[')+fmt(a)+', '+fmt(b)+(')' if hi else ']')

def select(truth):
    scores=read('scores.csv')
    assert 'Cu' not in set(scores.system)
    ranks,choices,rows=[],[],[]
    outcomes={}
    # Одна и та же неизвестная величина у повторно выбранного состава.
    # На каждом симплексе фиксированного порядка наблюдений разность
    # ожиданий кусочно-линейна. Для границ достаточно вершин куба.
    censored=truth[truth.relation=='lt']
    assert len(censored)==10 and (censored.mm==5).all()
    endpoints=5*np.array(list(product([0,1],repeat=len(censored))),dtype=float).T
    box=dict(zip(censored.id,endpoints))
    groups=['run','system','model','rule']
    for (run,s,model,rule),groupset in scores.groupby(groups,sort=False):
        data=truth[truth.system==s].set_index('id')
        ids=data.index.to_numpy()
        n=len(ids)
        dmax=data.mm.max()
        low=np.where(data.relation=='lt',0.,data.mm)
        high=data.mm.to_numpy(float)
        xyz=data[XYZ].values
        nc=groupset.center.nunique()
        frame=dict(run=run,system=s,series=data.series.iat[0],model=model,rule=rule)
        variants={1:defaultdict(float),3:defaultdict(float)}
        for center,g in groupset.groupby('center'):
            assert set(g.id)==set(ids) and g.id.is_unique
            v=g.set_index('id').loc[ids].cost.values
            for j,i in enumerate(ids):
                same=tied(v,v[j])
                first=1+int(np.sum((v<v[j])&~same))
                last=first+int(same.sum())-1
                ranks.append(dict(**frame,center=center,id=i,at=list_at(xyz[j]),cost=v[j],
                          predicted_first=first,predicted_last=last,observed_mm=data.relation.iat[j]+fmt(high[j]),
                          best=bool(data.best.iat[j]),observed_first=1+int((low>=5).sum()) if low[j]==0 else
                          1+int((low>low[j]).sum()),observed_last=n if low[j]==0 else int((low>=low[j]).sum())))
            for k in variants:
                sets=boundary(v,k)
                for indices in sets:
                    variants[k][tuple(sorted(indices))]+=1/(nc*len(sets))
        for k,sets in variants.items():
            assert abs(fsum(sets.values())-1)<1e-9
            rec=dict(**frame,k=k)
            terms=[]
            draws=[]
            for inds,w in sets.items():
                idx=list(inds)
                a=max(low[idx])
                b=max(high[idx])
                hit=int(a==dmax)
                terms.append([a*w,b*w,hit*w])
                if b>a:
                    draws.append((idx,w))
                if model!='Random' or (run,rule)==('base','direct'):
                    choices.append(dict(**rec,probability=w,ids=' '.join(ids[idx]),
                              compositions=' + '.join(map(list_at,xyz[idx])),D=interval(a,b,hi=True),
                              Hit=hit,loss=interval(dmax-b,dmax-a,lo=True)))
            a,b,hit=map(fsum,zip(*terms))
            if model=='Random':
                m=int(data.best.sum())
                assert abs(hit-(1-comb(n-m,k)/comb(n,k)))<1e-10
            # Только полностью цензурированные наборы вносят неопределённость.
            loss=np.full(endpoints.shape[1],dmax-a)
            for idx,w in draws:
                loss-=w*np.maximum.reduce([box[ids[j]] for j in idx])
            assert np.allclose([min(loss),max(loss)],[dmax-b,dmax-a])
            outcomes[run,s,model,rule,k]=loss
            if model=='Random':
                chosen=f'C({n},{k})'
            elif len(sets)<=6:
                chosen=' | '.join(' + '.join(map(list_at,xyz[list(idx)])) for idx in sets)
            else:
                chosen='see selections.csv'
            rows.append(dict(task='B',**rec,status='ok',n_centers=nc,n_sets=len(sets),selected=chosen,
                             D_star=dmax,D=interval(a,b,hi=True),D_lower=a,D_upper=b,Hit=hit,
                             loss=interval(dmax-b,dmax-a,lo=True),loss_lower=dmax-b,loss_upper=dmax-a,
                             censored=bool(draws)))
    save('rankings.csv',ranks)
    save('selections.csv',choices)
    paired=[]
    for (run,s,left,rule,k),v in outcomes.items():
        if left not in ['Theta2','Gallego2','Toop2']:
            continue
        for right in ['H','P_HS','P_HSS','Rc','RF','Theta1','Gallego1','Toop1','Theta2','Table_PHSS','Medoid','Random']:
            rkey=(run,s,right,rule,k)
            if right==left or rkey not in outcomes:
                continue
            diffs={s:v-outcomes[rkey]}
            if s=='Ni' and (run,'Co',left,rule,k) in outcomes and (run,'Co',right,rule,k) in outcomes:
                diffs['Ni+Co']=(diffs[s]+outcomes[run,'Co',left,rule,k]-outcomes[run,'Co',right,rule,k])/2
            for name,x in diffs.items():
                a,b=min(x),max(x)
                # x[0] при всех неизвестных нулевых. Отклонение от этого
                # значения однородно, поэтому ненулевой экстремум открыт.
                lo,hi=a<x[0]-1e-10,b>x[0]+1e-10
                paired.append(dict(run=run,system=name,rule=rule,k=k,left=left,right=right,
                        loss_difference=interval(a,b,lo,hi),lower=a,upper=b,lower_open=lo,upper_open=hi))
    save('loss_contrasts.csv',paired)
    return pd.DataFrame(rows)

def evaluate():
    for manifest in [read_json('prediction_hashes.json'),read_json('protocol.json')['inputs_sha256']]:
        for name,sha in manifest.items():
            if digest(name)!=sha:
                raise RuntimeError(f'Контрольная сумма не совпала — {name}')
    t=audit()
    a=location(t)
    summarize(a)
    b=select(t)
    save('metrics.csv',pd.concat([a,b],ignore_index=True))
    print('metrics.csv  SHA-256',digest('metrics.csv'),flush=True)

if __name__=='__main__':
    evaluate()
