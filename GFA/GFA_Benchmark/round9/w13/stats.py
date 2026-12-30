"""Verify every score, leader set and pair against round 8. Distinguish source and chemical weighting."""
from round9.w13.common import *
from scipy.stats import binomtest
from scipy.special import gammaln
from fractions import Fraction
def split_scores(b,k):
    val=b[k].values;d=b.low.values
    assert np.isfinite(val).all()
    i,j=np.where(d[:,None]<d)
    topbest=d==d.max();hi,eq,need=take(val,2)
    hit=top(val,2,topbest)
    prob=chance(len(d),topbest.sum(),2)
    delta=val[j]-val[i]
    valpair=np.where(abs(delta)<=1.e-9,.5,(delta>0).astype(float))
    assert abs(win(val,i,j)-sum(valpair))<1.e-10
    rows=[[b.system.iat[0],b.obs_id.iat[l],b.obs_id.iat[r],k,z]for l,r,z in zip(i,j,valpair)]
    return (len(b),len(i),valpair.mean(),hit,prob,d.max(),' | '.join(b.formula[topbest]),' | '.join(b.formula[hi]),int(need),' | '.join(b.formula[eq])),rows
def compare(a,name,sort):
    ref=old(name)
    b=a[ref.columns].sort_values(sort).reset_index(drop=True)
    ref=ref.sort_values(sort).reset_index(drop=True)
    for k in ref:
        if ref[k].dtype.kind in 'if':np.testing.assert_allclose(ref[k],b[k],rtol=0,atol=1.e-11,equal_nan=True,err_msg=name+' '+k)
        else:assert ref[k].fillna('').astype(str).equals(b[k].fillna('').astype(str)),(name,k)
def detail(x):
    rows=[];p=[]
    for s,g in x.groupby('system'):
        for k in x.columns[5:]:
            if not g[k].notna().any():continue
            r,u=split_scores(g,k)
            rows.append([s,g.originating_doi.iat[0],k,*r]);p+=u
    a=pd.DataFrame(rows,columns='system source method n pairs C hit2 random Dmax best fixed choose options'.split())
    z=pd.DataFrame(p,columns='system lower higher method correct'.split())
    compare(a,'series',['method','system']);compare(z,'allpairs',['system','method','lower','higher'])
    assert len(a)==66 and len(z)==5417
    return a,z
def overall(a):
    rows=[]
    for m,t in a.groupby('method'):
        h=a[(a.method=='H')&a.system.isin(t.system)]
        assert set(h.system)==set(t.system)
        rows.append([m,len(t),t.source.nunique(),t.n.sum(),t.pairs.sum(),t.C.mean(),t.hit2.mean(),t.random.mean(),h.C.mean(),h.hit2.mean(),t.groupby('source').C.mean().mean(),t.groupby('source').hit2.mean().mean(),np.average(t.C,weights=t.pairs)])
    z=pd.DataFrame(rows,columns='method systems sources n pairs C hit2 random same_H_C same_H_hit2 C_source hit2_source C_pooled_pairs'.split())
    compare(z,'summary',['method'])
    return z
def bootstrap(a):
    rows=[]
    for metric in ['C','hit2']:
        tab=a.pivot(index=['system','source'],columns='method',values=metric)
        for left,right in [('W','negP'),('H','negP'),('RF','negP'),('W','RF')]+[(c,'H')for c in tab if c.endswith(('_core','_extended','_binary'))]:
            dd=(tab[left]-tab[right]).dropna()
            for mode in ['system','source']:
                dif=dd.groupby(level=mode).mean().to_numpy()
                n=len(dif);p=(dif>1.e-9).sum();m=(dif< -1.e-9).sum()
                limits=[np.nan]*2 if n<2 else np.quantile(np.random.default_rng(20261228).choice(dif,size=(10000,n)).mean(1),[.025,.975])
                rows.append([metric,mode,left,right,n,dif.mean(),*limits,p,m,n-p-m,binomtest(p,p+m).pvalue if p+m else 1.])
    z=pd.DataFrame(rows,columns='metric block left right n delta low high better worse tied p_sign'.split())
    compare(z,'contrasts',['metric','block','left','right'])
    return z
def exact_cluster(a):
    # All ordered source bootstrap drawings (with replacement), compressed by multiplicities.
    # The ratio retains the original equal-chemistry estimand, unlike the source macro.
    out=[];counts=[]
    for metric in ['C','hit2']:
        m=a.pivot(index=['system','source'],columns='method',values=metric)
        for left,right in [('W','negP'),('H','negP'),('RF','negP'),('W','RF')]:
            d=(m[left]-m[right]).dropna()
            s=d.groupby(level='source').agg(['sum','count'])
            k=len(s);assert k==7
            def multiplicity():
                for parts in itertools.combinations_with_replacement(range(k),k):
                    n=np.bincount(parts,minlength=k)
                    yield [*n,math.factorial(k)//math.prod(math.factorial(int(z))for z in n)]
            b=np.array(list(multiplicity()),dtype=int)
            assert len(b)==math.comb(2*k-1,k) and b[:,-1].sum()==k**k
            weights=b[:,-1];num=b[:,:-1]@s['sum'];den=b[:,:-1]@s['count'];val=num/den
            order=np.argsort(val);q=np.cumsum(weights[order]);p=val[order][np.searchsorted(q,[.025*k**k,.975*k**k])]
            out.append([metric,left,right,len(d),k,len(b),k**k,d.mean(),np.average(val,weights=weights),*p,weights[val>1e-9].sum()/k**k,weights[abs(val)<=1e-9].sum()/k**k])
            if left=='W'and right=='negP':
                counts.extend([[metric,i,*list(b[i]),den[i],val[i]]for i in range(len(b))])
    return pd.DataFrame(out,columns='metric left right n k count_vectors ordered_draws observed mean_boot q025 q975 p_positive p_tie'.split()),pd.DataFrame(counts,columns=['metric','id',*s.index,'multiplicity','n_systems','delta'])
def policy(a):
    # Exact Poisson-binomial distributions, conditional on independent random draws of two compositions in each chemistry.
    z=[];dist=[]
    for m,b in a.groupby('method'):
        for mode in ['uniform','predicted_ties']:
            pmf=np.ones(1)
            for p in b['random' if mode=='uniform'else 'hit2']:
                pmf=np.convolve(pmf,[1-p,p])
            assert abs(sum(pmf)-1)<1e-12
            dist.extend([[m,mode,len(b),i,p]for i,p in enumerate(pmf)])
            if mode=='uniform':base=pmf
        assert abs(np.arange(len(base))@base-b.random.sum())<1e-10
        # Probability of strictly more/fewer successes than an independent random policy.
        diff=np.convolve(pmf,base[::-1])
        n=len(b)
        z.append([m,n,b.hit2.sum(),b.random.sum(),diff[n+1:].sum(),diff[n],diff[:n].sum()])
    return pd.DataFrame(z,columns='method systems expected_hits random_hits prob_more prob_equal prob_less'.split()),pd.DataFrame(dist,columns='method rule systems hits probability'.split())
def sensitivity(x):
    g=fixed();rp=get('rf_predictions');raw=get('rf_raw')
    d=get('rf_cohorts').fillna('').set_index('case').dropped_source
    scores=[];obs=[];sens=[]
    for name,b in cases(g):
        z=x.set_index('obs_id').loc[b.obs_id].reset_index();r=rp[rp.case==name].set_index('obs_id')
        z['RF_retrain']=z.obs_id.map(r.refit)
        assert np.max(abs(z.RF-z.obs_id.map(r.restricted)))<1.e-10
        p=raw[raw.case==name].pivot(index='obs_id',columns='seed',values='pred')
        for sd in p:z['seed'+str(sd)]=z.obs_id.map(p[sd])
        ks=['W','negP','H','RF','RF_retrain']+['seed'+str(sd) for sd in p]
        brief={}
        for k in ks:
            rows=[]
            for s,v in z.groupby('system'):
                v1,_=split_scores(v,k)
                rows.append([s,*v1[:5]])
                obs.append([name,d[name],s,k,*v1[:5]])
            t=pd.DataFrame(rows,columns=['s','n','pairs','C','hit2','random'])
            brief[k]=t.C.mean()
            scores.append([name,d[name],k,len(t),b.originating_doi.nunique(),len(z),t.pairs.sum(),t.C.mean(),t.hit2.mean(),t.random.mean()])
        if name in ['all','drop_7','drop_6','without_fig4']:
            sens.append([{'drop_7':'no_patent','drop_6':'no_Laws'}.get(name,name),len(b),len(t),t.pairs.sum(),brief['W'],brief['negP'],brief['H']])
    compare(pd.DataFrame(sens,columns='case n systems pairs W negP H'.split()),'sensitivity',['case'])
    return pd.DataFrame(scores,columns='case omitted method systems sources n pairs C hit2 random'.split()),pd.DataFrame(obs,columns='case omitted system method n pairs C hit2 random'.split())
def main(record=False):
    x=get('predictions')
    a,z=detail(x);u=overall(a);ci=bootstrap(a)
    cl,weights=exact_cluster(a);pol,pmf=policy(a)
    bs,each=sensitivity(x)
    for nm,df in [('series',a),('pairs',z),('macro',u),('contrasts',ci),('cluster',cl),('cluster_weights',weights),('hit_counts',pol),('hit_pmf',pmf),('sensitivity',bs),('sensitivity_systems',each)]:
        save(nm,df,record)
    print('Reproduced R8',len(a),'series,',len(z),'pair scores,',len(ci),'contrasts. Macro scores, source bootstrap, uniform reference and sensitivity refits OK.')
if __name__=='__main__':main('--record'in sys.argv)
