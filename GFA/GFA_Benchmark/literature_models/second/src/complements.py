"""Common list, measurements only. No fitting on identities, formula order or test labels."""
from dataio import *
import argparse,time
from gfa_bench.ml import magpie,PROPS
from predict import forest,weighted,raw
import xlit
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import MinMaxScaler
from joblib import Parallel,delayed
from itertools import combinations
from math import log
from threadpoolctl import threadpool_limits
seeds=[20261228,20261229,20261230]
# Liu-style controls. Equal number of descriptors. Values assigned once per element.
rand=np.random.default_rng(seeds[0]).normal(size=(len(ELEMENTS),22))
def mixed(e,x):
    j=[ELEMENTS.index(el)for el in e]
    p=magpie()[j][:,[0,7,6,2,1,4,5]].copy()
    p[:,2]=[radii.get(el,np.nan) for el in e]
    m=x@p
    sig=np.sqrt(np.maximum(0,((p[None,:,:]-m[:,None,:])**2*x[:,:,None]).sum(1)))
    stats=np.stack([m,sig],axis=2).reshape(len(x),14)
    a,b=np.triu_indices(3,1)
    w=x[:,a]*x[:,b];w=w/w.sum(1,keepdims=True)
    G=np.c_[stats,np.tile(np.ptp(p[:,:5],axis=0),(len(x),1)),-(x*np.log(x)).sum(1),
            w@np.abs(p[a,:5]-p[b,:5]),w@(p[a,:3]*p[b,:3]),np.full(len(x),3.),x.max(1)]
    assert G.shape==(len(x),30)
    def six(prop):
        mu=x@prop
        mode=np.where(np.isclose(x,x.max(1,keepdims=True),rtol=0,atol=1e-12)[:,:,None],prop,np.inf).min(1)
        a=np.stack([np.tile(v,(len(x),1))for v in (prop.min(0),prop.max(0),np.ptp(prop,axis=0))]+[mu,(abs(prop-mu[:,None,:])*x[:,:,None]).sum(1),mode],axis=2)
        return a.reshape(len(x),-1)
    return {'M12_phys5':six(p[:,:5]),'M12_random5':six(rand[j,:5]),
            'M12_phys22':six(magpie()[j]),'M12_random22':six(rand[j]),'CTRL_S4_RF':G}
def dataset(d):
    sets={}
    for s,g in d.groupby('system'):
        e=s.split('-');x=g[XYZ].values
        v=mixed(e,x);b=mixed(e[::-1],x[::-1,::-1])
        for k,a in v.items():
            np.testing.assert_allclose(a,b[k][::-1],atol=1e-9,rtol=1e-10)
            sets.setdefault(k,[]).append(pd.DataFrame(a,index=g.obs_id))
    return {k:pd.concat(v)for k,v in sets.items()}
def ids(u):
    return digest('\n'.join(f'{i}|{y:.17g}' for i,y in zip(u.obs_id,u.low)))
def job(name,u,t,ref,F,base,out,maps,grids):
    start=time.perf_counter()
    preds=[];logs=[];counts=[];proof=[]
    w=weighted(u);w/=w.mean()
    q=xlit._rows(raw(u),heats,{'X21_R'})['X21_R']
    small=(u.low.values<5)&np.isfinite(q).all(1)
    pipes=[]
    for seed in seeds:
        ab=xlit.fit(raw(u),u.low.values,seed,heats,only=['X21_C','X21_R'])
        low=None
        if small.sum()>=2:
            sc=MinMaxScaler().fit(q[small])
            low=(sc,xlit._regressor('X21_R',seed).fit(sc.transform(q[small]),u.low.values[small]))
        trees={}
        for k,X in F.items():
            a=X.loc[u.obs_id].values;ok=np.isfinite(a).all(1)
            if ok.sum()>=2:trees[k]=forest(seed,100).fit(a[ok],np.log10(u.low.values[ok]),sample_weight=w[ok])
            logs.append(dict(fold=name,seed=seed,model_id=k,n_train=ok.sum(),train_hash=ids(u[ok])))
        logs.append(dict(fold=name,seed=seed,model_id='X21_mix',n_train=len(u),train_hash=ids(u),n_lower=small.sum(),n_upper=len(ab.used['X21_R']),n_class=len(ab.used['X21_C']),
                         lower_ids=' '.join(u.obs_id[small]),upper_ids=' '.join(u.obs_id.iloc[ab.used['X21_R']]),class_ids=' '.join(u.obs_id.iloc[ab.used['X21_C']])))
        pipes.append((seed,trees,ab,low))
    def infer(e,x):
        f=mixed(e,x);a=xlit.features(e,x,heats,['X21_R'])['X21_R'];ok=np.isfinite(a).all(1)
        v={}
        for seed,trees,ab,low in pipes:
            est=ab(e,x);h=est['X21_R'];p=est['X21_C'];z=np.full(len(x),np.nan)
            if low and ok.any():z[ok]=low[1].predict(low[0].transform(a[ok]))
            v.setdefault('X21_mix',[]).append(p*h+(1.-p)*z)
            for k in ['X21_C','X21_R']:v.setdefault(k,[]).append(est[k])
            for k,b in f.items():
                pred=np.full(len(b),np.nan);good=np.isfinite(b).all(1)
                if k in trees and good.any():pred[good]=trees[k].predict(b[good])
                v.setdefault(k,[]).append(pred)
        return {k:np.array(a)for k,a in v.items()}
    for s,g in t.groupby('system'):
        e=s.split('-');g=g.sample(frac=1,random_state=seeds[0]);x=g[XYZ].values
        res=infer(e,x);other=infer(e,x[::-1])
        for k,a in res.items():
            np.testing.assert_allclose(a,other[k][:,::-1],rtol=1e-10,atol=1e-10,equal_nan=True)
            if k in ['X21_R','X21_C']:
                r=ref[(ref.fold==name)&(ref.model_id==k)].pivot(index='seed',columns='obs_id',values='raw_score').loc[seeds,g.obs_id].values
                np.testing.assert_allclose(r,a,atol=1e-12,rtol=1e-12,equal_nan=True)
                proof.append(dict(fold=name,system=s,model_id=k,n=a.size,max_abs_error=np.nanmax(abs(a-r))))
                continue
            for seed,y in zip(seeds,a):
                for i,z in zip(g.obs_id,y):
                    preds.append((name,i,k,seed,z if k=='X21_mix' else 10.**z,'ok' if np.isfinite(z)else 'missing','' if np.isfinite(z) else 'incomplete_fit_or_features'))
        for i,j in combinations(e,2):
            has=lambda el:np.array([el in ss.split('-')for ss in u.system])
            a=has(i);b=has(j);n=int((a&b).sum())
            counts.append(dict(fold=name,system=s,i=i,j=j,n_train=len(u),n_i=a.sum(),n_j=b.sum(),n_ij=n,PMI=log(n*len(u)/(a.sum()*b.sum()))if n else np.nan))
        if name=='blocked' or not maps:continue
        for n in grids:
            with np.load(base/'maps'/f'{s}_{n}.npz')as grid:x=grid['fractions']
            terms=[]
            for j in range(0,len(x),20000):
                r=infer(e,x[j:j+20000])
                terms.append({k:(b.mean(0) if k=='X21_mix'else 10.**b.mean(0))for k,b in r.items()if k not in ['X21_C','X21_R']})
            z={k:np.concatenate([a[k]for a in terms])for k in terms[0]}
            np.savez_compressed(out/'maps'/f'{s}_{n}.npz',**z)
    print('checked',name,round(time.perf_counter()-start,2),'s',flush=True)
    return preds,logs,counts,proof
def stack_check(base,out,d):
    a=read(base/'z23_oof.csv');b=read(base/'z23_seed.csv');f=read(base/'z23_fits.csv')
    cols=['KNN','XGB','DNN']; rows=[];metrics=[]
    for (fold,seed),u in a.groupby(['fold','seed']):
        spl=read(base/'splits'/f'{fold}.csv');test=set(spl[spl.role=='test'].obs_id)
        tr=set(spl[spl.role=='train'].obs_id);assert set(u.obs_id)==tr and len(u)==len(tr)
        files=f[(f.fold==fold)&(f.seed==seed)]
        for rr in files.itertuples():
            src=set(rr.train_ids.split());v=set(rr.validation_ids.split())
            assert not (src&v or src&test or v&test)and src|v<=tr and v==set(u.loc[u.inner_source==rr.inner_source,'obs_id'])
            assert not any(block(d.loc[sorted(src)],d.loc[sorted(v)]))
        y=d.loc[u.obs_id].low.values
        model=LinearRegression().fit(u[cols].values,y)
        testpred=b[(b.fold==fold)&(b.seed==seed)]
        assert set(testpred.obs_id)==test
        yhat=model.predict(testpred[cols].values)
        np.testing.assert_allclose(yhat,testpred.pred_mm,rtol=1e-11,atol=1e-11)
        E=u[cols].values-y[:,None]
        for i,j in combinations(range(3),2):
            metrics.append(dict(fold=fold,seed=seed,left=cols[i],right=cols[j],rmse_left=np.mean(E[:,i]**2)**.5,rmse_right=np.mean(E[:,j]**2)**.5,correlation=np.corrcoef(E[:,i],E[:,j])[0,1],n=len(E),max_error_replay=abs(yhat-testpred.pred_mm).max()))
        for k in cols:
            rows.extend((fold,i,'Z23_'+k,seed,z,'ok','')for i,z in zip(testpred.obs_id,testpred[k]))
    write(out/'z23_check.csv',metrics)
    return rows
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=P);ap.add_argument('--out',type=P);ap.add_argument('--maps',action='store_true')
    a=ap.parse_args();base=a.base;out=a.out;(out/'maps').mkdir(exist_ok=True,parents=True)
    c=js(base/'config.json');d=read(base/'labels.csv');b=read(base/'training_blocked.csv')
    data=pd.concat([d,b],ignore_index=True).drop_duplicates('obs_id');F=dataset(data)
    write(out/'S4_features.csv',F['CTRL_S4_RF'].rename_axis('obs_id').reset_index())
    write(out/'random_table.csv',pd.DataFrame(rand,index=ELEMENTS).rename_axis('el').reset_index())
    stack=stack_check(base,out,data.set_index('obs_id',drop=False))
    ref=read(base/'seeds.csv')
    jobs=Parallel(n_jobs=3)(delayed(job)(name,u,t,ref,F,base,out,a.maps,c['grids'])for name,u,t in folds(d,b,c))
    combined=[sum(v,[])for v in zip(*jobs)]
    write(out/'seeds.csv',pd.DataFrame(combined[0]+stack,columns='fold obs_id model_id seed pred_mm status reason'.split()))
    for k,v in zip(['fits','PMI_support','x21_check'],combined[1:]):write(out/(k+'.csv'),v)
if __name__=='__main__':
    main()
