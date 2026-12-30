import numpy as np
from scipy.stats import kendalltau,spearmanr,binomtest
from scipy.special import comb
from sklearn.metrics import average_precision_score,roc_auc_score,matthews_corrcoef
from .data import *
EPS=1.e-9
def pairs(g):
    l,h,a,b=g.low.to_numpy(),g.high.to_numpy(),g.open_low.to_numpy(),g.open_high.to_numpy()
    if g.target.iat[0]=='AM':
        i,j=np.flatnonzero(l==0),np.flatnonzero(l==1)
        return np.repeat(i,len(j)),np.tile(j,len(i))
    return np.where((h[:,None]<l)|( (h[:,None]==l) & ((b[:,None]+a)>0)))
def win(z,i,j):
    diff=z[j]-z[i]
    return np.sum(diff>EPS)+.5*np.sum(abs(diff)<=EPS)
def chance(n,m,k):
    return 1-float(comb(n-m,k)/comb(n,k)) if n>=k else np.nan
def take(z,k):
    v=np.partition(z,-k)[-k];hi=z>v+EPS;eq=abs(z-v)<=EPS
    return hi,eq,k-hi.sum()
def top(z,k,leaders):
    if len(z)<k:return np.nan
    hi,eq,r=take(z,k)
    return 1. if (hi&leaders).any() else chance(eq.sum(),(eq&leaders).sum(),r)
def expected_best(z,k,y):
    if len(z)<k:return np.nan
    hi,eq,r=take(z,k)
    yy=np.sort(y[eq])
    if hi.any():yy=np.maximum(yy,max(y[hi]))
    return np.dot(yy,comb(np.arange(len(yy)),r-1))/comb(len(yy),r)
def enrich(y,z,k):
    a,b,r=take(z,k);return (y[a].sum()+r*y[b].mean())/k
def binary(row,z,y,m,cell_w):
    both=len(np.unique(y))>1
    row.update(prevalence=y.mean(),AUC=row['C'],AP=average_precision_score(y,z) if both else np.nan,
       cell_AUC=roc_auc_score(y,z,sample_weight=cell_w) if both else np.nan)
    row['AP_lift']=row['AP']-row['prevalence']
    for pct in [5,10]:row['am'+str(pct)]=enrich(y,z,int(np.ceil(len(y)*pct/100)))
    if m.startswith(('RF','Linear','HGB','ET','Xie','transfer','strict','neighbor','Ward','CrabNet')):
        p=z>(0 if m=='Xie' else .5)
        se=p[y==1].mean() if y.sum() else np.nan
        sp=1-p[y==0].mean() if y.min()==0 else np.nan
        row.update(sensitivity=se,specificity=sp,BA=(se+sp)/2,MCC=matthews_corrcoef(y,p) if both else np.nan,FPR=1-sp,FNR=1-se)
        if m!='Xie':row['brier_raw']=np.mean((z-y)**2)
def diagnostics(m,X,z,model,i,j,y):
    p=np.array(model['centres'][m])
    u=X[:,None,:]-p
    idx=abs(u).sum(2).argmin(1);u=u[np.arange(len(X)),idx]
    c=abs(u).argmax(1);direction=np.sign(u[np.arange(len(X)),c])
    part=np.stack([idx,c,direction],1)
    uniq,cnt=np.unique(part,axis=0,return_counts=True)
    a,b,s=uniq[cnt.argmax()]
    simple=-X.max(1);same=abs(simple[j]-simple[i])<=EPS
    tri=np.triu_indices(len(z),1)
    signs=lambda t:np.where(abs(t)<=EPS,0,np.sign(t))
    return dict(dominant_share=cnt.max()/len(z),branch=int(a+1),component=int(b+1),direction=s,
        rank_match=np.mean(signs(z[tri[0]]-z[tri[1]])==signs(simple[tri[0]]-simple[tri[1]])) if len(z)>1 else np.nan,
        max_tied_pairs=same.sum(),C_fixedmax=win(z,i[same],j[same])/same.sum() if same.sum() else np.nan)
def evaluate_series(g,S,model):
    y=g.low.to_numpy();h=g.high.to_numpy();n=len(g)
    am=g.target.iat[0]=='AM'
    X=g[['x1','x2','x3']].to_numpy();i,j=pairs(g);q=len(i)
    possible=np.ones(n,bool);possible[i]=False
    known=possible.sum()==1 or np.all(h[possible]==y[possible])
    if am and y.max()==0:possible[:]=False
    strong=possible if known else np.zeros(n,bool)
    keys=dict(track=g.track.iat[0],system=g.system.iat[0],series_id=g.series_id.iat[0],seen=g.seen.iat[0],screened=g.screened.iat[0],family=g.family.iat[0],
        n=n,pairs=q,leaders=int(possible.sum()),known_leader=known,exact=bool((y==h).all()),major=min(X[possible].max(1))*100 if possible.any() and known else np.nan)
    if am:
        _,u,c=np.unique(np.floor(X*50+1e-9),axis=0,return_inverse=True,return_counts=True);wt=1/c[u]
    out=[];diags=[]
    for m in S:
        z=S[m].to_numpy(float)
        if not np.isfinite(z).all():continue
        correct=win(z,i,j);row=dict(keys,method=m,correct=correct,C=correct/q if q else np.nan)
        for k in [1,2]:
            r=chance(n,possible.sum(),k) if known else np.nan
            v=top(z,k,possible)
            row.update({f'hit{k}':v if known else np.nan,f'rand{k}':r,f'gain{k}':v-r,f'hit{k}_upper':v,f'hit{k}_lower':v if known else (min(top(z,k,np.arange(n)==i0) for i0 in np.flatnonzero(possible)) if n>=k else np.nan)})
            if not am and (y==h).all() and (y>0).all() and g.target.iat[0]=='Dmax_mm':
                row['loss_log'+str(k)]=np.log10(max(y))-expected_best(z,k,np.log10(y))
        if am:binary(row,z,y,m,wt)
        else:
            if (y==h).all() and q and np.ptp(z)>EPS:
                row['rho']=spearmanr(y,z).statistic;row['tau']=kendalltau(y,z).statistic
            if m.startswith(('RF','Linear','ET','HGB','Xie')):
                mask=(y==h)&(y>0 if g.target.iat[0]=='Dmax_mm' else np.isfinite(y))
                if mask.any():row['logMAE']=np.mean(abs(z[mask]-(np.log10(y[mask]) if g.target.iat[0]=='Dmax_mm' else y[mask])))
        if model['centres'].get(m) and known and possible.any():
            row['d']=-max(z[possible]);row['d_measured']=-max(z)
            row.update({f'within{t}':float(row['d']<=t+EPS) for t in (2,5,10)})
        if m in ['W','H']:
            d=dict(keys,method=m,**diagnostics(m,X,z,model,i,j,y))
            if known and possible.any():
                w=model['centres']['W']
                if w:d['W10_bound']=100*np.maximum(0,X[possible,None,:]-np.asarray(w)[None,:,:]/.9).sum(-1).min()
                d['H_impossible']=float(keys['major']>100*(2-np.sqrt(2))+5)
            diags.append(d)
        out.append(row)
    return out,diags
def categories(g):
    if g.track.iat[0]=='rod':
        yield 'primary',g[(g.n>=5)&(g.pairs>=3)&~g.seen]
        yield 'rod_no_tc',g[(g.n>=5)&(g.pairs>=3)&~g.seen&~g.system.eq('Cu-Ga-Zr')]
        yield 'primary_screened_out',g[(g.n>=5)&(g.pairs>=3)&~g.seen&~g.screened]
    if g.track.iat[0] in ['meltspin','sputter','D01_sputter']:
        yield 'all',g[g.n>=2]
    yield 'new',g[(g.n>=2)&~g.seen]
    yield 'new5',g[(g.n>=5)&~g.seen]
    yield 'new10',g[(g.n>=10)&~g.seen]
    yield 'unseen_screen',g[(g.n>=2)&~g.seen&~g.screened]
def paired(df,nboot=10000):
    effects=[];leave=[];summary=[];system=[]
    rng=np.random.default_rng(20261228)
    contrasts=[tuple(x.split('-')) for x in registration()['comparisons'] if '-' in x]
    contrasts+=[('W',k) for k in ['F_1300','F_1600','F2_1300','F2_1600','Linear','RF_PW','W_reserve','Inoue']]+[('RF_PWH','RF_P'),('RF_PH','RF_P'),('RF','RF_frac')]
    for t,allg in df.groupby('track'):
        for label,g in categories(allg):
            if g.empty:continue
            metrics=['C','hit1','hit2','gain1','gain2','d','within2','within5','within10','major','loss_log1','loss_log2','logMAE','AP','AP_lift','prevalence','am5','am10','cell_AUC','BA','MCC','FPR','FNR','brier_raw','rho','tau']
            ms=[k for k in metrics if k in g]
            a=g.groupby(['method','system'])[ms].mean().reset_index()
            system.append(a.assign(track=t,scope=label))
            for k,v in a.groupby('method'):
                u=g[g.method==k]
                summary.append(dict(track=t,scope=label,method=k,systems=len(v),systems_C=v.C.count(),median_C=v.C.median() if v.C.notna().any() else np.nan,pooled_C=u.correct.sum()/u.pairs.sum() if u.pairs.sum() else np.nan,**v[ms].mean().to_dict()))
            if label in ('new5','unseen_screen','new10','primary_screened_out') and t!='rod':cons=[('W','negP'),('W','negMax'),('RF_PW','RF_P'),('W','RF')]
            else:cons=contrasts
            for m,k in cons:
                b=g[g.method==m];c=g[g.method==k]
                if b.empty or c.empty:continue
                ix=['system','series_id']
                z=b.set_index(ix)[['C','hit2']].join(c.set_index(ix)[['C','hit2']],lsuffix='_a',rsuffix='_b',how='inner')
                for value in ('C','hit2'):
                    sub=z[[value+'_a',value+'_b']].dropna().groupby(level=0).mean()
                    if sub.empty:continue
                    x,y=sub.to_numpy().T;delta=x-y;N=len(delta)
                    base=dict(track=t,scope=label,A=m,B=k,metric=value)
                    lo,hi=np.quantile(delta[rng.integers(0,N,(nboot,N))].mean(1),[.025,.975]) if N>1 else (np.nan,np.nan)
                    w=(delta>1e-12).sum();l=(delta< -1e-12).sum()
                    effects.append(dict(base,n_systems=N,mean_A=x.mean(),mean_B=y.mean(),difference=delta.mean(),low=lo,high=hi,wins=w,losses=l,ties=N-w-l,
                       p_sign=binomtest(w,w+l).pvalue if w+l else np.nan,p_min=min(1,2.**(1-w-l)) if w+l else np.nan))
                    if label in ['all','new','primary']:
                        for s,da,db,v in zip(sub.index,x,y,delta):
                            leave.append(dict(base,system=s,value_A=da,value_B=db,difference=v,without=(delta.sum()-v)/(N-1) if N>1 else np.nan))
    save(summary,'summary.csv');save(pd.concat(system),'system_metrics.csv');save(effects,'paired_effects.csv');save(leave,'leave_one_out.csv')
def evaluate(nboot=10000):
    d=pd.read_parquet('data/analysis.parquet')
    models=js('data/solutions.json')
    ph=pd.read_parquet('data/physics.parquet')
    S=ph.drop(columns=[k for k in ph if k.startswith('d') and k!='delta'])
    paths=sorted(P('data').glob('ml_*.parquet'))
    if paths:
        ml=pd.concat([pd.read_parquet(p) for p in paths]);assert ml.index.is_unique and set(ml.index)<=set(S.index)
        S=S.join(ml)
    for f in ('data/transfer.parquet','data/strict.parquet','data/ward.parquet','data/crab.parquet'):
        if P(f).exists():
            a=pd.read_parquet(f)
            assert a.index.is_unique and set(a.index)<=set(S.index)
            S=S.join(a)
    v=d[['obs_id','system','source','source_row','series_id','track','low','high','open_low','open_high','seen','screened','composition_id']].set_index('obs_id')
    v.join(S).reset_index().to_parquet('predictions_oof.parquet',index=False)
    S=S[[k for k in S if not re.search('_202612[0-9]{2}$',k)]]
    rows=[];diags=[]
    for (s,t,id),g in d.groupby(['system','track','series_id']):
        a,b=evaluate_series(g,S.loc[g.obs_id],models[s]);rows+=a;diags+=b
    df=pd.DataFrame(rows);save(df,'series_metrics.csv');save(diags,'diagnostics.csv')
    paired(df,nboot)
    cover=[]
    for (t,f),g in d.groupby(['track','family']):
        for m in S:
            val=np.isfinite(S.loc[g.obs_id,m].to_numpy());ng=g[val].system.nunique()
            cover.append(dict(track=t,family=f,method=m,rows=len(g),predicted=val.sum(),n_systems=g.system.nunique(),computable=ng,
              two=sum(len(models[s]['centres'].get(m,[]))==2 for s in g.system.unique()) if m in next(iter(models.values()))['centres'] else None))
    save(cover,'method_coverage.csv')
if __name__=='__main__':evaluate()
