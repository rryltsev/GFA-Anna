"""Fixed R8 specification, all and leave-selected observations out. No admission of proxy diameters."""
from round9.w14.amend import amend,flags
from round9.w14.plan import D,R,W,A,B
from round9.w13.common import fixed,rank,table
from gfa_bench.ml import ELEMENTS,features
from sklearn.ensemble import RandomForestRegressor
from threadpoolctl import threadpool_limits
import numpy as np,pandas as pd,itertools,sys,hashlib
def save(name,t,record):
    p=D/(name+'.csv')
    if record:
        assert not p.exists(),p
        t.to_csv(p,index=False,encoding='utf-8-sig',float_format='%.17g')
    z=table(p);assert list(z)==list(t)
    for k in z:
        if t[k].dtype.kind in 'iuf':np.testing.assert_allclose(z[k],t[k],rtol=1.e-13,atol=1.e-13,equal_nan=True)
        else:assert list(z[k].fillna('').astype(str))==list(t[k].fillna('').astype(str)),k
def sets(g):
    more=amend()
    x=set(g[g.system=='Mg-Yb-Zn'].formula);u=set(itertools.chain.from_iterable(flags.values()))
    cases={'all':set(),'no_patent':x,**{n:set(v)for n,v in flags.items()},'union':u,'union_no_patent':u|x,'ho_all':set(flags['ho_range']+more),'combined':u|set(more),'combined_no_patent':u|x|set(more)}
    assert len(cases)==13 and not set(more)&u
    for name,v in cases.items():
        assert not v-set(g.formula)
        reason=pd.Series(np.where(g.formula.isin(v),'flag','kept'),index=g.index)
        for s,b in g[reason=='kept'].groupby('system'):
            if len(b)<5 or sum(a!=c for a,c in itertools.combinations(b.low,2))<3:reason.loc[b.index]='below_minimum'
        if 'union'in name or 'combined'in name:assert set(g[reason=='below_minimum'].system)=={'Ce-Cu-Ga'}
        else:assert 'below_minimum'not in set(reason)
        yield name,np.where(reason=='kept')[0],reason
def fit(record=False,train=False):
    g=fixed();cs=list(sets(g));g=g.reset_index(drop=True)
    ids=np.array([[ELEMENTS.index(e)for e in s.split('-')]for s in g.system])
    X=features(ids,g[['x1','x2','x3']].values)[1];y=np.log10(g.low.values)
    assert X.shape==(120,256)
    checks=[];raw=[];drops=[]
    p=D/'stress_raw.csv'
    if not train:cached=table(p).set_index(['case','seed','obs_id']).pred
    with threadpool_limits(limits=1):
        for case,idx,reason in cs:
            if train:print(case,len(idx),'eligible',flush=True)
            for j in range(len(g)):
                drops.append([case,g.obs_id[j],g.system[j],g.formula[j],reason[j]])
            for s,tests in g.loc[idx].groupby('system',sort=True):
                assert tests.originating_doi.nunique()==1
                src=tests.originating_doi.iloc[0];te=tests.index.to_numpy()
                tr=np.array([j for j in idx if g.originating_doi[j]!=src and g.system[j]!=s])
                for k in ['duplicate_group','system','originating_doi','obs_id']:assert not set(g.loc[tr,k])&set(tests[k])
                assert all(reason[j]=='kept'for j in np.r_[tr,te])
                _,inv,n=np.unique(g.loc[tr].system.values,return_counts=True,return_inverse=True)
                w=1/n[inv];w/=w.mean()
                assert np.ptp(np.bincount(inv,weights=w))<1.e-12
                code=hashlib.sha256('\n'.join(g.obs_id[tr]).encode()).hexdigest()
                for seed in [20261228,20261229,20261230]:
                    if train:
                        rf=RandomForestRegressor(n_estimators=500,min_samples_leaf=2,max_features=.5,random_state=seed,n_jobs=1)
                        out=rf.fit(X[tr],y[tr],sample_weight=w).predict(X[te])
                        assert np.isfinite(out).all()and len(rf.estimators_)==500
                    else:out=np.array([cached.loc[case,seed,i]for i in g.obs_id[te]])
                    checks.append([case,s,src,seed,len(te),len(tr),len(n),g.originating_doi[tr].nunique(),code])
                    raw.extend([[case,seed,s,i,q] for i,q in zip(g.obs_id[te],out)])
    a=pd.DataFrame(checks,columns='case test_system source seed n_test n_train systems_train sources_train train_ID_hash'.split())
    out=pd.DataFrame(raw,columns='case seed system obs_id pred'.split())
    assert out.groupby(['case','obs_id']).size().eq(3).all()
    ref=table(B/'rf_raw.csv')
    for k,t in [('all','all'),('no_patent','drop_7')]:
        ix=['seed','obs_id'];base=ref[ref.case==t].set_index(ix).pred
        assert np.max(abs(out[out.case==k].set_index(ix).pred.loc[base.index]-base))<1.e-12
    save('stress_raw',out,record);save('stress_folds',a,record);save('stress_members',pd.DataFrame(drops,columns='case obs_id system formula status'.split()),record)
    print('Stress',len(a),'training fits with 3 seeds',len(out),'point forecasts. Both references reproduced.')
    return g,cs,out
def main(record=False,train=False):
    g,cs,r=fit(record,train)
    base=table(B/'predictions.csv').set_index('obs_id').loc[g.obs_id].reset_index()
    rows=[];ss=[];pairs=[]
    for case,idx,reason in cs:
        u=base.loc[idx].copy()
        u['RF_old']=u.RF;u['RF']=u.obs_id.map(r[r.case==case].groupby('obs_id').pred.mean())
        assert u.RF.notna().all()
        for s,b in u.groupby('system'):
            for step in ['W','negP','H','RF','RF_old','h15_core']:
                if step=='h15_core'and s!='B-Co-W':continue
                y=b.low.values;x=b[step].values
                assert np.isfinite(x).all()
                i,j=np.where(y[:,None]<y)
                n=len(y);m=int((y==max(y)).sum());p=1-(n-m)*(n-m-1)/n/(n-1)
                a,h=rank(x,y)
                assert n>=5 and len(i)>=3
                rows.append([case,s,step,n,len(i),a,h,p])
        t=pd.DataFrame([a for a in rows if a[0]==case],columns='case system method n pairs C hit2 chance'.split())
        d=t.pivot(index='system',columns='method',values=['C','hit2'])
        for k,v in t.groupby('method'):
            pp=[s for s in v.system]
            n=g.loc[idx];p=n[n.system.isin(pp)]
            ss.append([case,k,len(v),p.originating_doi.nunique(),v.n.sum(),v.pairs.sum(),v.C.mean(),v.hit2.mean(),v.chance.mean()])
        for k in ['C','hit2']:
            z=d[k]['W']-d[k].negP;p=d[k].dropna(subset=['h15_core'])
            pairs.append([case,k,len(z),z.mean(),sum(z>1.e-9),sum(z< -1.e-9),sum(abs(z)<=1.e-9),p.H.iloc[0],p.h15_core.iloc[0]])
    for a,v,c in [('stress',ss,'case method systems sources n pairs C hit2 random'),('stress_delta',pairs,'case metric systems W_minus_negP better worse tied H_BCoW H15_BCoW'),('stress_by_system',rows,'case system method n pairs C hit2 random')]:
        save(a,pd.DataFrame(v,columns=c.split()),record)
    t=table(D/'stress.csv');u=table(B/'sensitivity.csv')
    for k,z in [('all','all'),('no_patent','drop_7')]:
        for m in ['H','W','negP','RF']:
            a=t[(t.case==k)&(t.method==m)]
            b=u[(u.case==z)&(u.method==('RF_retrain'if m=='RF'else m))]
            for c in ['C','hit2','pairs','n','random']:assert abs(a[c].iloc[0]-b[c].iloc[0])<1.e-12
    print('Original and new complete-case checks',len(t))
if __name__=='__main__':main('--record'in sys.argv,'--train'in sys.argv)
