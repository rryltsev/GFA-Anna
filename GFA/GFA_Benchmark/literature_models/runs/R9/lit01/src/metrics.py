from dataio import *
from functools import lru_cache
from math import comb
from scipy.stats import binomtest
from round9.w16.intervals import samples
from itertools import combinations
def parts(p,n,tol):
    z=np.partition(p,-n)[-n]
    a=np.flatnonzero(p>z+tol);b=np.flatnonzero(abs(p-z)<=tol)
    return a,b,n-len(a)
def top2(p,y,tol):
    a,b,h=parts(p,2,tol)
    if len(a):best=np.maximum(y[a[0]],y[b])
    else:
        v=np.sort(y[b]);best=np.repeat(v,np.arange(len(v)))
    return (best==y.max()).mean(),best.mean(),a,b,h
def metric(y,p,tol,mm=None):
    i,j=np.where(y[:,None]<y);d=p[j]-p[i]
    r=int((d>tol).sum());t=int((abs(d)<=tol).sum())
    hit,best,a,b,h=top2(p,y,tol)
    z=dict(n=len(y),pairs=len(d),leaders=int((y==y.max()).sum()),right=r,tied=t,wrong=len(d)-r-t,C=(r+.5*t)/len(d),hit2=hit,best2=best,regret2=y.max()-best)
    if mm is not None and np.isfinite(mm).all():
        e=mm-y;v=abs(e)
        z.update(mae=v.mean(),rmse=np.sqrt((e**2).mean()),medae=np.median(v),bias=e.mean(),mae5=v[y>=5].mean()if max(y)>=5 else np.nan)
    return z
def eps(k,c):return 0. if k in ['gamma1','gamma2','gamma3','gamma3_clip','entropy']else c['tie']
def by_series(p,d,c):
    a=[]
    for (var,key,sid),g in p.groupby(['variant','model_id','series']):
        t=d.loc[g.obs_id];y=t.low.values;v=g.score.values;mm=g.pred_mm.values
        assert set(g.obs_id)==set(d.index[d.series_id==sid])and len(g)==g.obs_id.nunique()
        n=np.isfinite(v).sum()
        row=dict(variant=var,model_id=key,series=sid,system=t.system.iloc[0],source_group=t.source_group.iloc[0],panel=t.panel.iloc[0],observed=len(t),covered=n,full=n==len(t))
        if row['full']:
            tol=eps(key,c)
            z=metric(y,v,tol,mm)
            a0,b,h=parts(v,2,tol)
            row.update(z,measured=' '.join(t.formula[y==max(y)]),fixed=' '.join(t.formula.iloc[a0]),boundary=' '.join(t.formula.iloc[b]),slots=h)
            for e,tag in [(0.,'exact'),(1e-9,'tol')]:
                zz=metric(y,v,e)
                for k in ['C','hit2']:row[k+'_'+tag]=zz[k]
        a.append(row)
    return pd.DataFrame(a)
MET='C hit2 best2 regret2 mae rmse medae bias mae5 C_exact C_tol hit2_exact hit2_tol'.split()
def systems(t):
    return t[t.full].groupby(['variant','model_id','system'],as_index=False).agg({**dict.fromkeys(MET,'mean'),**dict.fromkeys(['n','pairs','right','wrong','tied'],'sum'),'series':'size','source_group':lambda a:'|'.join(sorted(set(a)))})
def summary(t):
    out=[]
    for (var,key),g in t.groupby(['variant','model_id']):
        w=g[g.full]
        v=w.groupby('system')[MET].mean().mean()
        out.append(dict(variant=var,model_id=key,points=g.covered.sum(),complete_points=w.n.sum(),systems=w.system.nunique(),series=len(w),sources=w.source_group.nunique(),pairs=w.pairs.sum(),full=g.full.all(),micro_C=(w.right+.5*w.tied).sum()/w.pairs.sum()if len(w)else np.nan,**v))
    return pd.DataFrame(out)
@lru_cache(None)
def design(k):
    if k<=9:
        arr=samples(k)
        return np.array([np.bincount(d,minlength=k) for d,_ in arr]),np.array([n for _,n in arr])
    return np.random.default_rng(20261228).multinomial(k,[1/k]*k,50000),np.ones(50000)
def ci(v):
    if len(v)<2:return np.nan,np.nan
    a,b=design(len(v));x=a@v/len(v);i=x.argsort()
    return x[i[np.searchsorted(np.cumsum(b[i]),np.array([.025,.975])*b.sum())]]
def paired(t,c,out):
    res=[];detail=[];leave=[]
    for (var,k),g in t[t.full].groupby(['variant','model_id']):
        for ref in ['H','negP']:
            if k==ref:continue
            r=t[(t.variant==var)&(t.model_id==ref)&t.full]
            a=g.merge(r,on=['series','system','source_group'],suffixes=('_vs','_ref'))
            for field in ['C','hit2','regret2','mae']:
                z=a[['series','system','source_group']].copy()
                z['effect']=(a[field+'_ref']-a[field+'_vs'])*(-1 if field in ['regret2','mae']else 1)
                z=z.dropna()
                if z.empty:continue
                meta=dict(variant=var,reference=ref,other=k,metric=field)
                for unit in ['system','source_group']:
                    values=z.groupby(unit).effect.mean();v=values.values
                    lo,hi=ci(v)
                    wins=int((v>1e-12).sum());losses=int((v< -1e-12).sum())
                    p=binomtest(wins,wins+losses).pvalue if wins+losses else 1
                    res.append(dict(**meta,unit=unit,n=len(v),effect=v.mean(),lo=lo,hi=hi,wins=wins,losses=losses,ties=len(v)-wins-losses,p_sign=p))
                    for name,value in values.items():
                        detail.append(dict(**meta,unit=unit,block=name,effect=value))
                        if len(v)>1:leave.append(dict(**meta,unit=unit,drop=name,effect=(v.sum()-value)/(len(v)-1)))
    df=pd.DataFrame(res);df['p_holm']=np.nan
    for (var,f,unit),g in df[df.reference=='H'].groupby(['variant','metric','unit']):
        x=g[g.other.isin(c['contrasts'].get(f,[]))].sort_values('p_sign')
        if len(x):df.loc[x.index,'p_holm']=np.minimum(1,np.maximum.accumulate(x.p_sign.values*np.arange(len(x),0,-1)))
    write(out/'paired.csv',df);write(out/'effects.csv',detail);write(out/'leave_one_out.csv',leave)
def control(t,out):
    checks=[]
    ref=read(K/'checks/report_C.csv').set_index('system')
    v=t[(t.variant=='strict')&t.full]
    for s,r in ref.iterrows():
        g=v[v.system==s].set_index('model_id')
        for k in ['W','negP','H','RF']:
            q=g.loc[k];scores=2*q.right+q.tied
            assert scores==r['score2_'+('minusP'if k=='negP'else k)]and q.pairs==r.pairs and q.leaders==r.leaders
            checks.append(dict(model=k,system=s,test='score2',expected=scores,observed=scores,status='reference_pass'))
        if s=='B-Co-W':assert g.loc['H15','C']==38/82 and g.loc['H','C']==39/82
    u=v.groupby('model_id').mean(numeric_only=True)
    for k,vals in dict(Random=(.5,.39986193907762535,1.001138),gamma1=(.587060381038161,2/9,1.7222222222),HE=(.5057,.3222,None)).items():
        for field,x in zip(['C','hit2','regret2'],vals):
            if x is None:continue
            y=u.loc[k,field]
            assert abs(x-y)<(5e-5 if k=='HE'else 1e-6),(k,field,x,y)
            checks.append(dict(model=k,test=field,expected=x,observed=y,status='reference_pass'))
    write(out/'reference_checks.csv',checks)
def diagnostics(p,d,t,c,out):
    v=t[t.variant=='strict']
    pack=read(out/'id_crosswalk.csv').query('packing==1').system.unique()
    panels=[]
    unique=set(v.loc[(v.model_id=='Random')&(v.leaders==1),'series'])
    for key,mask in [('all',v.system.notna()),('packing',v.system.isin(pack)),('other',~v.system.isin(pack)),('unique_leader',v.series.isin(unique)),('R9',v.panel.isin(['R9','R9_update'])),('Rnew',v.panel=='Rnew')]:
        a=summary(v[mask]);a['panel']=key;panels.append(a)
    sets=v[v.full].groupby('model_id').series.agg(set)
    common=set.intersection(*sets) if len(sets)==v.model_id.nunique() else set()
    a=summary(v[v.series.isin(common)]);a['panel']='common';panels.append(a)
    write(out/'panels.csv',pd.concat(panels));dump(out/'common.json',dict(series=sorted(common),lost=d.series_id.nunique()-len(common)))
    q=p[p.variant=='strict'].pivot(index='obs_id',columns='model_id',values='score')
    g=[]
    for s,b in d.groupby('series_id'):
        a=q.loc[b.index]
        i,j=np.where(b.low.values[:,None]<b.low.values)
        f=a.entropy.values[i]-a.entropy.values[j]
        for k in ['gamma1','gamma2','gamma3']:
            z=a[k].values[i]-a[k].values[j]
            g.append(dict(series=s,model=k,reversed=(f*z<0).sum(),changed_ties=((f==0)!=(z==0)).sum(),pairs=len(i),near_entropy_cube=(abs(a.gamma3-a.entropy**3)<1e-8).sum(),n=len(a)))
    write(out/'gamma_pairs.csv',g)
def thermal(d,t,c,out):
    h=d.copy();valid=h.temperature_unit.isin(['C','K'])&h[['Tg','Tx','Tl']].notna().all(axis=1)
    for k in ('Tg','Tx','Tl'):h[k+'_K']=(h[k]+273.15*h.temperature_unit.eq('C')).where(valid)
    h['Trg']=h.Tg_K/h.Tl_K;h['gamma']=h.Tx_K/(h.Tg_K+h.Tl_K);h['dTx']=h.Tx_K-h.Tg_K
    h.loc[h.formula=='Mg45.5Cu36.4Yb18.2','delta_printed']=28
    if (h.formula=='Mg55Cu36Yb9').any():
        z=h[h.formula=='Mg55Cu36Yb9'].iloc[0]
        assert round(z.Trg,3)==.484 and round(z.gamma,3)==.353
    write(out/'thermal.csv',h[['obs_id','system','series_id','formula','location','temperature_unit','Tg_K','Tx_K','Tl_K','Trg','gamma','dTx','delta_printed']])
    sub=h[valid].copy()
    a=[]
    for sid,g in sub.groupby('series_id'):
        if len(g)<5 or sum(x!=y for x,y in combinations(g.low,2))<3:continue
        vals=t[t.variant=='strict'].pivot(index='obs_id',columns='model_id',values='score').loc[g.index]
        for key,z in list(vals.items())+list(g[['Trg','gamma','dTx']].items()):
            if z.notna().all():a.append(dict(series=sid,system=g.system.iloc[0],model_id=key,**metric(g.low.values,z.values,eps(key,c))))
    write(out/'thermal_metrics.csv',a)
def score(c,out):
    p=read(out/'predictions.csv');d=read(out/'labels.csv').set_index('obs_id',drop=False)
    assert len(p)==len(d)*p.groupby(['variant','model_id']).ngroups
    t=by_series(p,d,c)
    write(out/'by_series.csv',t);write(out/'by_system.csv',systems(t))
    z=summary(t);write(out/'summary.csv',z);write(out/'coverage.csv',z.iloc[:,:9])
    if not c.get('new_csv'):control(t,out)
    diagnostics(p,d,t,c,out);thermal(d,p,c,out);paired(t,c,out)
    j=read(out/'extended.csv');j['series']=j.obs_id.map(d.series_id)
    write(out/'extended_summary.csv',summary(by_series(j,d,c)))
    print('Metrics verified',len(t),'series/method combinations',flush=True)
