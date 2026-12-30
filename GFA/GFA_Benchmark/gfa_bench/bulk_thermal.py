"""Fold-local adaptation of the 17-feature Ghorbani et al. model. Run after gfa_bench ml."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.feature_selection import RFE
from sklearn.model_selection import ShuffleSplit
from sklearn.metrics import mean_absolute_error,r2_score
from .rcoff import sheet
from .bulk_audit import validate,sha,read,dump
from .metrics import pairs, top, win

def formula(T):
    g,x,l=T.T
    a=x-g
    return np.column_stack([g/l,a,x/l,x/g+g/l,x*g/(l-x)**2,x/(g+l),
        (2*x-g)/l,x/(l-g),g/l*(a/g)**.143,g/x-2*g/(g+l),
        (2*x-g)/(x+l),(x+g)/l*(a/l)**.0728,g/l+a/x,g/x-g/(1.3*l),
        a/(l-g),g*a/(l-x)**2,(3*x-2*g)/l])

def score(g,method,scope):
    y=g.low.to_numpy()
    p=g[method].to_numpy()
    base=dict(scope=scope,model=method,n=len(y),R2=r2_score(y,p),MAE_mm=mean_absolute_error(y,p))
    series=[]
    for (system,series_id),s in g.groupby(['system','series_id']):
        i,j=pairs(s)
        if len(i)==0:continue
        z=s[method].to_numpy();truth=s.low.to_numpy()
        series.append(dict(system=system,series=series_id,n=len(s),pairs=len(i),
            model=method,C=win(z,i,j)/len(i),hit2=top(z,2,truth==truth.max()),scope=scope))
    out=[]
    for k in (2,5):
        q=pd.DataFrame([r for r in series if r['n']>=k and (k==2 or r['pairs']>=3)])
        if not len(q):
            out.append(dict(base,k=k,systems=0)); continue
        m=q.groupby('system')[['C','hit2']].mean()
        out.append(dict(base,k=k,systems=len(m),series=len(q),macro_C=m.C.mean(),macro_hit2=m.hit2.mean()))
    return out,series

def archived(t):
    f='raw/bulk/D07_resultbest17.xlsx'
    orig=sheet(ZipFile(f),1)
    p=orig.dropna().astype(float)
    indices=p.A.to_numpy(int)
    p['xlsx_row']=indices+2
    p['xlsx_D']=t.loc[indices+2,'W'].to_numpy(float)
    p['match']=np.isclose(p.B,p.xlsx_D)
    p.to_csv('data/bulk_D07_archived_check.csv',index=False)
    splits={}
    for n in (714,715):
        ss=ShuffleSplit(n_splits=10000,test_size=.2,random_state=12432)
        splits[str(n)]=[i for i,(_,test) in enumerate(ss.split(np.zeros((n,1)))) if np.array_equal(np.sort(test),np.sort(indices))]
    r2=r2_score(p.B,p.C);mae=mean_absolute_error(p.B,p.C)
    assert abs(r2-float(orig.loc[146,'B']))<1.e-10 and abs(mae-float(orig.loc[147,'B']))<1.e-10
    dump('data/bulk_D07_archived_check.json',dict(file=f,sha256=sha(f),n=len(p),unique_indices=p.A.nunique(),
         match=int(p.match.sum()),R2=r2,MAE=mae,matches_in_released_shuffle_split=splits))

def main():
    validate()
    protocol=Path('inputs/bulk_D07_model.json')
    assert sha(protocol)==Path('inputs/bulk_D07_model.sha256').read_text().split()[0]
    for f,digest in read(protocol)['sources'].items():assert sha(f)==digest,f
    data=pd.read_parquet('data/analysis.parquet')
    d=data[data.source.eq('D07')].copy().set_index('obs_id')
    assert (d.low==d.high).all() and (d.low>0).all() and not d.index.duplicated().any()
    t=sheet(ZipFile('raw/bulk/D07_Final Dataset.xlsx'),1).iloc[1:].dropna(subset=['B'])
    archived(t)
    X=formula(t[['C','D','E']].to_numpy(float))
    published=t[list('FGHIJKLMNOPQRSTUV')].to_numpy(float)
    diff=np.abs(X-published)
    dt=pd.DataFrame(dict(xlsx_row=t.index,max_abs_diff=diff.max(1),worst_feature=diff.argmax(1)+1,
                          close=np.isclose(X,published,atol=1e-9,rtol=1e-9).all(axis=1)))
    dt.to_csv('data/bulk_D07_formula_check.csv',index=False)
    assert np.isfinite(X).all()
    f=pd.DataFrame(X,index=t.index,columns=range(1,18))
    x=f.loc[d.source_row.astype(int)].set_axis(d.index)
    assert np.allclose(t.loc[d.source_row.astype(int),'W'].to_numpy(float),d.low)
    folds=read('splits/D07_proxy.json')
    audit=[]; preds=[]
    for fold in folds:
        for screen in ['chem','chem_ref']:
            a=d.loc[fold['train']]; b=d.loc[fold['test']]
            if screen=='chem_ref':
                a=a[a.reference.ne('')&~a.reference.isin(b.reference)]
                b=b[b.reference.ne('')]
                assert set(a.reference).isdisjoint(b.reference)
            assert set(a.system).isdisjoint(b.system)
            assert set(a.composition_id).isdisjoint(b.composition_id)
            assert set(a.index).isdisjoint(b.index)
            assert len(a)>=2
            for n in [17,13]:
                model=RandomForestRegressor(n_estimators=45,max_depth=12,random_state=0,n_jobs=1)
                if n==13:model=RFE(model,n_features_to_select=13,step=1)
                model.fit(x.loc[a.index],a.low)
                z=model.predict(x.loc[b.index])
                key=f'RF{n}_{screen}'
                chosen=list(range(1,18)) if n==17 else (np.flatnonzero(model.support_)+1).tolist()
                audit.append(dict(key=key,seed=fold['seed'],fold=fold['fold'],features=chosen,
                                  train=a.index.tolist(),test=b.index.tolist()))
                preds.extend(dict(obs_id=k,seed=fold['seed'],fold=fold['fold'],method=key,pred_mm=v) for k,v in zip(b.index,z))
    pred=pd.DataFrame(preds)
    assert not pred.duplicated(['obs_id','seed','method']).any()
    pred.to_csv('data/bulk_D07_predictions_by_seed.csv',index=False)
    dump('splits/bulk_D07_features.json',audit)
    avg=pred.groupby(['obs_id','method']).pred_mm.agg(['count','mean'])
    assert avg['count'].eq(3).all()
    z=avg['mean'].unstack()
    d=d.join(z)
    assert d.RF17_chem.notna().all() and d.RF13_chem.notna().all()
    d[['source_row','series_id','system','reference','seen','low',*z.columns]].to_csv('data/bulk_D07_predictions.csv')
    results=[];ss=[]
    for method in z.columns:
        g=d.dropna(subset=[method])
        for scope,mask in [('full',g),('nondevelopment',g[~g.seen.astype(bool)])]:
            y,s=score(mask,method,scope)
            ss.extend(s);results.extend(y)
    pd.DataFrame(results).to_csv('data/bulk_D07_thermal_scores.csv',index=False)
    pd.DataFrame(ss).to_csv('data/bulk_D07_thermal_series.csv',index=False)
    print('formula agreement',int(dt.close.sum()),'/',len(dt),'max diff',dt.max_abs_diff.max())
    print(pd.DataFrame(results).to_string(index=False))
if __name__=='__main__':main()
