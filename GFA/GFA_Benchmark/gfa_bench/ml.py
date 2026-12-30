"""Fixed out of system fits. Only exact, same-process training responses."""
from .data import *
from .predict import tables
import os,zipfile,time,glob,warnings
from functools import lru_cache
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier,ExtraTreesRegressor,ExtraTreesClassifier,HistGradientBoostingClassifier,HistGradientBoostingRegressor
from sklearn.svm import SVC,SVR
from sklearn.linear_model import LogisticRegression,Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.model_selection import GroupKFold
from joblib import Parallel,delayed
from threadpoolctl import threadpool_limits
from scipy.spatial.distance import cdist
SEEDS=[20261228,20261229,20261230]
PROPS='Number MendeleevNumber AtomicWeight MeltingT Column Row CovalentRadius Electronegativity NsValence NpValence NdValence NfValence NValence NsUnfilled NpUnfilled NdUnfilled NfUnfilled NUnfilled GSvolume_pa GSbandgap GSmagmom SpaceGroupNumber'.split()
@lru_cache(None)
def magpie():
    with zipfile.ZipFile(glob.glob('raw/matminer-*.whl')[0]) as f:
        dat=[]
        for k in PROPS:
            ar=f.read('matminer/utils/data_files/magpie_elementdata/'+k+'.table').decode().splitlines()
            v=pd.to_numeric(pd.Series(ar),errors='coerce').reindex(range(len(ELEMENTS))).to_numpy()
            dat.append(np.where(np.isfinite(v),v,np.nanmean(v)))
    return np.array(dat).T
def features(idx,x):
    a=magpie()[idx]
    lo,hi=a.min(1),a.max(1)
    mean=(a*x[:,:,None]).sum(1)
    md=np.where(np.isclose(x,x.max(1)[:,None],atol=1.e-12,rtol=0)[:,:,None],a,np.inf).min(1)
    desc=np.stack([lo,hi,hi-lo,mean,(abs(a-mean[:,None])*x[:,:,None]).sum(1),md],axis=2).reshape(len(x),-1)
    st=np.column_stack([np.full(len(x),3.)]+[(x**i).sum(1)**(1/i) for i in [2,3,5,7,10]])
    fr=np.zeros((len(x),len(ELEMENTS)));fr[np.arange(len(x))[:,None],idx]=x
    return fr,np.column_stack([fr,st,desc])
def matrix(d,ph):
    idx=np.array([[ELEMENTS.index(e) for e in s.split('-')] for s in d.system])
    X=d[['x1','x2','x3']].to_numpy()
    fr,base=features(idx,X)
    A=ph.loc[d.obs_id]
    p=A[['negP','negHR','delta','sigma','entropy']].to_numpy()
    ws={k:np.column_stack([A[['d'+k+'1','d'+k+'2']].to_numpy(),np.fmin(A['d'+k+'1'],A['d'+k+'2'])]) for k in ['W','H','fixed','random']}
    return dict(F=fr,M=base,P=p,W=ws['W'],H=ws['H'],C=ws['fixed'],R=ws['random'],X=p[:,1:3])
variants={'RF':'M','RF_P':'MP','RF_PW':'MPW','RF_PWH':'MPWH','RF_PH':'MPH','RF_Pfixed':'MPC','RF_Prandom':'MPR','RF_unweighted':'M','RF_frac':'F','Linear':'F','ET':'M','HGB':'M','Xie':'X'}
def foldsets(d,t):
    sys=d.system.to_numpy();groups=np.unique(sys)
    if len(groups)<2:return []
    splits=[]
    for seed in SEEDS:
        if len(groups)>15:
            it=GroupKFold(n_splits=5,shuffle=True,random_state=seed).split(d,groups=sys)
        else:it=((np.flatnonzero(sys!=k),np.flatnonzero(sys==k)) for k in groups)
        for n,(a,b) in enumerate(it):
            # Only positive exact D (or exact binary/Rc) for training.
            y=d.low.to_numpy();mask=(y==d.high.to_numpy())&np.isfinite(y)
            if d.target.iat[0]=='Dmax_mm':mask&=y>0
            a=a[mask[a]]
            if t not in ('sputter','meltspin','D01_sputter'):
                do=d.originating_doi.str.strip().str.lower()
                refs=set(do.iloc[b])-{'','nan','unknown'}
                a=a[~do.iloc[a].isin(refs).to_numpy()]
            assert set(sys[a]).isdisjoint(sys[b])
            assert set(d.duplicate_group.iloc[a]).isdisjoint(d.duplicate_group.iloc[b])
            splits.append(dict(seed=seed,fold=n,train=a.tolist(),test=b.tolist()))
    return splits
def ids(splits,d):
    return [{k:(d.obs_id.iloc[v].tolist() if k in ('train','test') else v) for k,v in f.items()} for f in splits]
def fit_one(m,A,B,y,groups,seed,clf,trees=500):
    with threadpool_limits(1):
        if not len(y) or clf and len(np.unique(y))<2:return np.full(len(B),np.nan)
        w=1/np.unique(groups,return_inverse=True,return_counts=True)[2][np.unique(groups,return_inverse=True)[1]]
        w/=w.mean()
        if m=='RF_unweighted':w[:]=1
        if not np.isfinite(A).all() or not np.isfinite(B).all():
            im=SimpleImputer(strategy='median',keep_empty_features=True).fit(A)
            A=im.transform(A);B=im.transform(B)
        if m in ('Linear','Xie'):
            sc=StandardScaler().fit(A,sample_weight=w);A=sc.transform(A);B=sc.transform(B)
            model=((LogisticRegression(C=1,max_iter=1000,random_state=seed) if clf else Ridge(alpha=1)) if m=='Linear' else (SVC() if clf else SVR()))
        elif m=='HGB':
            model=(HistGradientBoostingClassifier if clf else HistGradientBoostingRegressor)(max_iter=100,random_state=seed,early_stopping=False)
        else:
            cls=(ExtraTreesClassifier if clf else ExtraTreesRegressor) if m=='ET' else (RandomForestClassifier if clf else RandomForestRegressor)
            kw=dict(class_weight='balanced_subsample' if m!='ET' else 'balanced') if clf else {}
            model=cls(n_estimators=trees,min_samples_leaf=2,max_features=.5,random_state=seed,n_jobs=1,**kw)
        model.fit(A,y,sample_weight=w)
        if clf:return model.decision_function(B) if m=='Xie' else model.predict_proba(B)[:,1]
        return model.predict(B)
def output_job(key,t,m,i,f,mat,y,sys,clf,trees=500):
    path=P('cache/ml')/key/f'{m}_{i}.npz'
    if path.exists():return
    st=time.perf_counter()
    a=np.array(f['train'],int);b=np.array(f['test'],int)
    x=np.column_stack([mat[k] for k in variants[m]])
    vals=fit_one(m,x[a],x[b],y[a],sys[a],f['seed'],clf,trees)
    missing=~np.isfinite(x[b]).all(axis=1)
    if m in ['RF_PW','RF_PWH','RF_PH','RF_Pfixed','Xie','RF_P','RF_Prandom']:vals[missing]=np.nan
    np.savez(path,vals=vals,seconds=time.perf_counter()-st,ntrain=len(a),ntest=len(b))
    if i==0:print(t,m,'fold0',round(time.perf_counter()-st,2),'sec',flush=True)
def inputs(d):
    y=d.low.to_numpy(float);clf=d.target.iat[0]=='AM'
    if d.target.iat[0]=='Dmax_mm':y=np.log10(np.where(y>0,y,np.nan))
    return y,clf
def run(tracks=None,methods=None):
    d=pd.read_parquet('data/analysis.parquet')
    ph=pd.read_parquet('data/physics.parquet')
    tracks=tracks or ['meltspin','sputter','D01_sputter','rod','Rc','D06_proxy','D15_proxy']
    methods=methods or list(variants)
    write('data/features.json',dict(fractions=ELEMENTS,stoichiometry=[0,2,3,5,7,10],properties=PROPS,
       stats=['minimum','maximum','range','mean','avg_dev','mode'],base_size=len(ELEMENTS)+6+6*len(PROPS),variants=variants,seeds=SEEDS,version=sha(__file__)))
    for t in tracks:
        g=d[d.track==t].reset_index(drop=True)
        if len(g)<2:continue
        folds=foldsets(g,t)
        if not folds:continue
        split='splits/'+t+'.json';write(split,ids(folds,g))
        mat=matrix(g,ph)
        y,clf=inputs(g)
        sys=g.system.to_numpy()
        key=hashlib.sha256((t+sha(split)+sha(__file__)).encode()+y.tobytes()+b''.join(v.tobytes() for v in mat.values())).hexdigest()[:20]
        path=P('cache/ml')/key;path.mkdir(parents=True,exist_ok=True)
        write(path/'run.json',dict(track=t,methods=methods,key=key,signature=sha(split)))
        print(t,len(g),len(folds),key,flush=True)
        Parallel(n_jobs=int(os.getenv('GFA_ML_JOBS','8')),backend='loky',batch_size=1)(
           delayed(output_job)(key,t,m,i,f,mat,y,sys,clf) for m in methods for i,f in enumerate(folds) if not (path/f'{m}_{i}.npz').exists())
        res=pd.DataFrame(index=g.obs_id);logs=[]
        for m in methods:
            z=np.full((3,len(g)),np.nan)
            for i,f in enumerate(folds):
                with np.load(path/f'{m}_{i}.npz') as w:
                    z[SEEDS.index(f['seed']),f['test']]=w['vals']
                    logs.append(dict(method=m,seed=f['seed'],fold=f['fold'],train=int(w['ntrain']),test=int(w['ntest']),time=float(w['seconds'])))
            res[m]=np.mean(z,axis=0)
            for j,k in enumerate(SEEDS):res[m+'_'+str(k)]=z[j]
        save(logs,'logs/ml_'+t+'.csv');res.to_parquet('data/ml_'+t+'.parquet')
if __name__=='__main__':
    import sys
    run(sys.argv[1:])
