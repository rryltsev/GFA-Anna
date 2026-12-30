from dataio import *
from criteria import scores,MODELS,LEE,ATOMIC,R9,HEAT,configurational,mismatch,gallego,equiatomic
from predict import weighted,lad
import argparse,time
from itertools import permutations
def run(base,out,maps=True):
    c=js(base/'config.json');d=read(base/'labels.csv');b=read(base/'training_blocked.csv')
    orig=read(base/'predictions.csv').query("variant=='strict'").pivot(index='obs_id',columns='model_id',values='score')
    (out/'maps').mkdir(parents=True,exist_ok=True)
    A=[];details=[];tests=[];cost=[];rows=[];fl=[]
    for s,g in pd.concat([d,b]).drop_duplicates('obs_id').groupby('system'):
        e=s.split('-');x=g[XYZ].values
        vals=scores(e,x);E=equiatomic(e,x);G=gallego(e,x);entropy=configurational(x)
        cov=mismatch(x,[LEE.get(a,np.nan)for a in e]);at=mismatch(x,[ATOMIC.get(a,np.nan)for a in e]);ref=mismatch(x,[R9.get(a,np.nan)for a in e])
        st=time.perf_counter()
        for perm in permutations(range(3)):
            rev=scores([e[i]for i in perm],x[::-1,perm])
            for k,a in vals.items():np.testing.assert_allclose(rev[k][::-1],a,rtol=1e-12,atol=1e-12,equal_nan=True)
        A.append(pd.DataFrame(vals,index=g.obs_id))
        det=pd.DataFrame(dict(obs_id=g.obs_id,formula=g.formula,system=s,equiatomic_H=E,Gallego_H=G,Sconfig_R=entropy,sigma_R9=ref,sigma_Lee=cov,sigma_Bhatt=at,PHS_pilot=-E*ref,negative_P_pilot=-E*ref*entropy,**vals))
        details.append(det)
        if s not in set(d.system):continue
        obs=det[det.obs_id.isin(orig.index)].set_index('obs_id')
        for k,h in [('PHS','PHS_pilot'),('negP','negative_P_pilot')]:
            v=orig.loc[obs.index,k];err=abs(obs[h]-v)
            np.testing.assert_allclose(v,obs[h],rtol=1.e-9,atol=1.e-10,equal_nan=True)
            tests.append(dict(system=s,reference=k,rows=len(v),max_delta=err.max(),permutations=6))
        if not maps:continue
        for n in c['grids']:
            with np.load(base/'maps'/f'{s}_{n}.npz')as z:grid=z['fractions']
            times=[]
            for it in range(3):
                ti=time.perf_counter();fields=scores(e,grid);times.append(time.perf_counter()-ti)
            cost.append(dict(system=s,cells=n*n,elapsed_med_s=np.median(times),models=len(fields),repetitions=len(times)))
            np.savez_compressed(out/'maps'/f'{s}_{n}.npz',**fields)
    z=pd.concat(A)
    for name,u,t in folds(d,b,c):
        for k in MODELS:
            y=z.loc[u.obs_id,k].values
            idx=np.isfinite(y);tr=u[idx]
            a,v=(lad(y[idx],tr.low.values,weighted(tr)) if len(tr)>1 else (np.nan,np.nan))
            th=digest('\n'.join(f'{i}|{j:.17g}'for i,j in zip(tr.obs_id,tr.low)))
            fl.append(dict(fold=name,model_id=k,intercept=a,slope=v,n_train=len(tr),train_hash=th,train_ids=' '.join(tr.obs_id),zero_slope=v==0))
            for r in t.itertuples():
                score=z.loc[r.obs_id,k];good=np.isfinite(score)
                rows.append(dict(snapshot=c['snapshot'],obs_id=r.obs_id,system=r.system,series=r.series_id,source_group=r.source_group,panel=r.panel,
                  fold=name,model_id=k,variant='blocked'if name=='blocked'else'strict',raw_score=score,score=score,pred_mm=a+v*score,p_ge5=np.nan,seed='fixed',seed_sd=0.,
                  n_train=len(tr),train_hash=th,status='ok'if good else 'missing',reason='' if good else 'no_thermochemical_input'))
    write(out/'predictions.csv',rows);write(out/'fits.csv',fl);write(out/'quantities.csv',pd.concat(details));write(out/'checks.csv',tests)
    if maps:write(out/'cost.csv',cost)
    print('PHS/PHSS',len(rows),'records','max delta',max(r['max_delta']for r in tests))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=P);ap.add_argument('--out',type=P);ap.add_argument('--maps',action='store_true')
    run(**vars(ap.parse_args()))
