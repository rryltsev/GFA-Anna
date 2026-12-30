"""Independent re-evaluation from CSV and reported interval labels. No training."""
import argparse, re, hashlib, json
from itertools import combinations
from math import comb
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
TOL=1.e-9
methods=['W','negP','H']
def interval(s):
    s=str(s).replace('≤','<=').replace('≥','>=').replace(' ','')
    if ',' in s:
        x,y=s[1:-1].split(',')
        return float(x),float(y),s.startswith('('),s.endswith(')')
    v=float(s.lstrip('<>='))
    if s.startswith('>'):return v,float('inf'),'=' not in s,False
    if s.startswith('<'):return 0.,v,False,'=' not in s
    return v,v,False,False

def ordered(a,b):
    if a[1]!=b[0]:return a[1]<b[0]
    return bool(a[3] or b[2])

def hit(z,candidates,k):
    cut=sorted(z,reverse=True)[k-1]
    must=set(i for i,v in enumerate(z) if v>cut+TOL)
    equal=[i for i,v in enumerate(z) if abs(v-cut)<=TOL]
    choices=[must.union(c) for c in combinations(equal,k-len(must))]
    assert len(choices)
    best=sum(bool(set(candidates)&c) for c in choices)/len(choices)
    worst=min(sum(i in c for c in choices) for i in candidates)/len(choices)
    return best,worst

def system(g,m,mode,signals):
    s=g.system.iloc[0]
    limits=[interval(x) for x in g.Dmm]
    for row,q in zip(g.itertuples(),limits):
        assert q==(row.low,row.high,bool(row.open_low),bool(row.open_high)),(s,row.Dmm,q)
    pairs=[]
    leaders=set(range(len(g)))
    for i,j in combinations(range(len(g)),2):
        if ordered(limits[i],limits[j]):pairs.append((i,j));leaders.discard(i)
        elif ordered(limits[j],limits[i]):pairs.append((j,i));leaders.discard(j)
    assert len(g)>=5 and len(pairs)>=3 and len(leaders)>0
    known=len(leaders)==1 or all(limits[i][0]==limits[i][1] for i in leaders)
    vals=g[m].to_numpy()
    if not np.isfinite(vals).all():return
    credit=0.;ties=0;bad=[]
    for i,j in pairs:
        gap=vals[j]-vals[i]
        if abs(gap)<=TOL:ties+=1;credit+=.5
        elif gap>0:credit+=1
        else:bad.append((limits[j][0]-limits[i][1],-gap,i,j))
    if bad:
        d,margin,a,b=max(bad)
        signals.append(dict(mode=mode,system=s,method=m,wrong=len(bad),pairs=len(pairs),ties=ties,
                            guaranteed_gap_mm=d,score_gap=margin,ranked_higher=g.formula.iat[a],
                            D_higher_rank=g.Dmm.iat[a],ranked_lower=g.formula.iat[b],D_lower_rank=g.Dmm.iat[b]))
    one=hit(vals,leaders,1)[0]
    two,worst=hit(vals,leaders,2)
    rand=sum(bool({i,j}&leaders) for i,j in combinations(range(len(g)),2))/comb(len(g),2)
    return dict(mode=mode,system=s,method=m,origin=g.originating_doi.iat[0],n=len(g),
                pairs=len(pairs),leaders=len(leaders),known_leader=known,correct=credit,C=credit/len(pairs),
                hit1=one if known else np.nan,hit2=two if known else np.nan,rand2=rand if known else np.nan,
                hit2_lower=two if known else worst,hit2_upper=two,wrong=len(bad),ties=ties)

def subsetdefs(c,prior,phase):
    mask=c.kind.isin(['baseline','primary','bounds'])
    clean=mask & ~c.original_RF
    if phase:
        return dict(all=mask,numeric=mask&c.kind.ne("bounds"),novel=clean,novel_numeric=clean&c.kind.ne('bounds'),
                    previous6=mask&c.index.isin(prior),newphases=mask&~c.index.isin(prior),
                    without_AgCuZr=mask&(c.index!='Ag-Cu-Zr'),novel_noscreen=clean&~c.screened)
    v=dict(main=mask,no_old_RF=clean,novel=clean,novel_noscreen=clean&~c.screened,
           novel_numeric=clean&c.exact.gt(0),novel_nosuperset=clean&~c.old_superset,
           novel_multi=clean&(c.index!='B-Co-Er'),novel_all_exact=clean&c.n.eq(c.exact),
           novel_unexposed=clean&~c.screened&~c.old_superset&~c.old_ref,
           novel_numeric_multi=clean&c.exact.gt(0)&(c.index!='B-Co-Er'))
    if 'wave' in c:
        v.update(previous12=clean&c.wave.eq('prior'),added=c.wave.eq('add'),previous20=mask&c.wave.eq('prior'))
    return v

def aggregate(df,c,previous,phase):
    sums=[];tests=[]
    for mode,g in df.groupby('mode'):
        for name,keep in subsetdefs(c,previous,phase).items():
            label=mode+'_'+name if phase else name
            f=g[g.system.isin(c.index[keep])]
            if f.empty:continue
            for method,u in f.groupby('method'):
                means=u[['C','hit1','hit2','rand2','hit2_lower','hit2_upper']].mean()
                sums.append(dict(subset=label,method=method,systems=len(u),sources=u.origin.nunique(),
                                 rows=u.n.sum(),pairs=u.pairs.sum(),C=means.C,C_median=u.C.median(),
                                 C_micro=u.correct.sum()/u.pairs.sum(),known=int(u.hit2.notna().sum()),
                                 hit1=means.hit1,hit2=means.hit2,random2=means.rand2,low2=means.hit2_lower,high2=means.hit2_upper))
            for a,b in [('H15','H'),('H15','W'),('H15','negP')] if phase else [('W','negP'),('W','H'),('H','negP')]:
                for metric in ['C','hit2']:
                    values=f.pivot(index=['system','origin'],columns='method',values=metric)
                    if not {a,b}<=set(values):continue
                    difference=(values[a]-values[b]).dropna().sort_index()
                    if not len(difference):continue
                    for block,x in [('system',difference),('publication',difference.groupby(level=1).mean())]:
                        n=len(x);v=x.to_numpy()
                        nwin=sum(v>TOL);nloss=sum(v< -TOL);non=int(nwin+nloss)
                        p=min(1.,2.*sum(comb(non,k) for k in range(min(nwin,nloss)+1))/(2**non))
                        rng=np.random.default_rng(20261228)
                        ix=rng.integers(0,n,(10000,n))
                        lo,hi=np.percentile(v[ix].sum(axis=1)/n,[2.5,97.5])
                        tests.append(dict(subset=label,left=a,right=b,block=block,metric=metric,n=n,delta=v.mean(),
                                          low=lo,high=hi,pos=nwin,neg=nloss,tie=n-non,p_sign=p))
    return pd.DataFrame(sums),pd.DataFrame(tests)

def run(old):
    dbase=ROOT/('expansion' if old else 'round3')
    hbase=ROOT/('branch_H/results' if old else 'round3/h15')
    dest=HERE/('previous' if old else 'current')
    dest.mkdir(exist_ok=True)
    paths={}
    def read(f):
        paths[str(f.relative_to(ROOT))]=hashlib.sha256(f.read_bytes()).hexdigest()
        return pd.read_csv(f,float_precision='round_trip')
    obs=read(dbase/'observations.csv')
    census=read(dbase/'systems.csv').set_index('system')
    previous=set(read(ROOT/'branch_H/results/series.csv').system)
    assert obs.obs_id.is_unique and census.index.is_unique and set(obs.system)==set(census.index)
    assert not obs.duplicated(['system','duplicate_group']).any()
    for s,g in obs.groupby("system"):
        assert g.series_id.nunique()==1 and g.originating_doi.nunique()==1
        assert g.previous_RF_system.eq(census.loc[s,'original_RF']).all()
        assert g.originating_doi.eq(census.loc[s,'origin']).all()
    if not old:
        prior=json.loads((dbase/'design.json').read_text(encoding='utf8'))['prior_RF_ternaries']
        assert set(census.index[census.original_RF])==set(census.index)&set(prior)
    checks=[];issues=[];signals=[]
    def compare(check,got,ref,keys,metrics,strict=True):
        ref=ref.set_index(keys)
        got=got.set_index(keys)
        assert got.index.is_unique and ref.index.is_unique
        if strict:assert not len(got.index.difference(ref.index)),(check,got.index.difference(ref.index))
        shared=got.index.intersection(ref.index)
        assert len(shared)>0
        for k in metrics:
            x=got.loc[shared,k].astype(float)
            y=ref.loc[shared,k].astype(float)
            fail=~np.isclose(x,y,rtol=0.,atol=1.e-11,equal_nan=True)
            checks.append(dict(check=check,metric=k,n=len(x),failed=int(fail.sum()),err_max=abs(x-y).max()))
            for i in x.index[fail]:issues.append(dict(check=check,metric=k,row=str(i),new=x[i],reference=y[i]))
    for phase,base in [(False,dbase),(True,hbase)]:
        methodlist=methods+(['H15'] if phase else [])
        pred=read(base/'predictions.csv')
        if not phase:pred['mode']='main'
        label='phase' if phase else 'basic'
        ref=read(base/('series.csv' if phase else 'series_metrics.csv'))
        if not phase:ref['mode']='main'
        rows=[]
        for mode,p in pred.groupby('mode'):
            selected=obs[obs.system.isin(p.system)]
            assert set(selected.obs_id)==set(p.obs_id)
            g=selected.merge(p[['obs_id','system','Dmm','formula']+methodlist],
                             on=['obs_id','system','Dmm','formula'],validate='one_to_one')
            assert len(g)==len(p)
            for _,sub in g.groupby('system'):
                for key in methodlist:
                    row=system(sub,key,mode,signals)
                    if row:rows.append(row)
        x=pd.DataFrame(rows)
        assert len(x)==len(ref[ref.method.isin(methodlist)])
        compare(label,x,ref,['mode','system','method'],['n','pairs','leaders','known_leader','correct','C','hit1','hit2','rand2','hit2_lower','hit2_upper'])
        if not phase:
            wide=x.pivot(index='system',columns='method',values='C')
            compare('systems',wide.reset_index(),census.reset_index(),['system'],methods)
            counts=x.groupby('system')[['n','pairs']].first().reset_index()
            compare('counts',counts,census.reset_index(),['system'],['n','pairs'])
        sm,pr=aggregate(x,census,previous,phase)
        sr=read(base/'summary.csv');br=read(base/'paired.csv')
        compare(label+'_summary',sm,sr,['subset','method'],list(sm.columns[2:]),False)
        compare(label+'_paired',pr,br,['subset','left','right','block','metric'],list(pr.columns[5:]),False)
        for suffix,frame in [('series',x),('summary',sm),('paired',pr)]:
            frame.to_csv(dest/(label+'_'+suffix+'.csv'),index=False,encoding='utf-8-sig')
        print(sm.loc[sm.subset.isin(['main','novel','core_all','core_novel'])].to_string(index=False))
    pd.DataFrame(signals).sort_values('guaranteed_gap_mm',ascending=False).to_csv(dest/'worst_reversals.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(checks).to_csv(dest/'agreement.csv',index=False,encoding='utf-8-sig')
    report=dict(files=paths,rows=len(obs),systems=len(census),cells=sum(q['n'] for q in checks),
                errors=issues,passed=not issues)
    (dest/'verified.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('Verified',report['cells'],'cells. Disagreements:',len(issues))
    assert not issues,issues[:3]

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--previous',action='store_true')
    args=parser.parse_args()
    run(args.previous)
