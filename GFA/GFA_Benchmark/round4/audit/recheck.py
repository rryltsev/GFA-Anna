"""Independent re-evaluation from CSV and reported interval labels. No training."""
import re, hashlib, json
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
    clean=mask & c.novel
    y=clean & c.exact.gt(0)
    papers=~c.origin.str.lower().str.startswith(('cn','us'))
    if phase:
        return dict(all=mask,numeric=mask&c.kind.ne("bounds"),target=y,target_bounds=clean,
                    previous10=mask&c.index.isin(prior),newphases=mask&~c.index.isin(prior),
                    without_AgCuZr=mask&(c.index!='Ag-Cu-Zr'),target_nopatent=y&papers)
    return dict(main=mask,baseline=c.kind.eq('baseline'),numeric=c.exact.gt(0),
          prior24=c.wave.eq('prior'),prior13=c.wave.eq("prior")&y,added=c.wave.eq('add'),
          target=y,target_n10=y&c.n.ge(10),all_unscreened_new=clean,
          target_unseen_higher=y&~c.old_superset,target_all_exact=y&c.n.eq(c.exact),
          target_no_secondary_before=y&~c.secondary_before,target_no_patent=y&papers,
          target_no_Mg=y&~c.index.str.contains('Mg'),target_no_Co=y&~c.index.str.contains('Co'),
          target_no_Pt=y&~c.index.str.contains('Pt'),target_no_ErB=y&(c.index!='B-Co-Er'),
          target_no_YbZn=y&(c.index!='Mg-Yb-Zn'),target_no_TaB=y&(c.index!='B-Co-Ta'),
          before_Landolt_filter=~c.original_RF&c.exact.gt(0))

def aggregate(df,c,previous,phase):
    sums=[];tests=[];loo=[]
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
            for a,b in [('W','negP'),('W','H'),('W','A0'),('H','negP'),('W','negMax'),('W','entropy'),('W','delta'),('W','fixed'),('W','RF'),('RF_PW','RF_P'),('RF_PH','RF_P'),('H15','H'),('HE15','HE'),('W10','W')]:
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
                        if n>1 and (a,b)==('W','negP'):
                            for i,idx in enumerate(x.index):
                                loo.append(dict(subset=label,block=block,metric=metric,
                                                excluded=idx[0] if block=='system' else idx,
                                                delta=np.delete(v,i).mean()))
    return pd.DataFrame(sums),pd.DataFrame(tests),pd.DataFrame(loo)

def validate_masks(db,obs,census,read,paths,dest):
    def manifest(path):
        path=ROOT/path
        paths[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        return json.loads(path.read_text(encoding='utf-8-sig'))
    lock=manifest('round4/locked.json')
    design=manifest('round4/design.json')
    for file,record in [('design',design),('locked',lock),('phase_inputs',manifest('round4/phase_inputs.json'))]:
        assert paths[str(Path('round4')/(file+'.json'))]==(db/(file+'.sha256')).read_text().strip()
        for p,h in record['sha256'].items():
            assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h, p
    reg=manifest('registration.json')
    blocked=set(reg['excluded'])
    screened=set(reg['landolt_previously_screened'])
    # Rebuild the independent chemistry mask from the original set of D06 rows.
    raw=read(ROOT/'data/bulk.csv')
    excluded_ref={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348',
        '10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
    excluded_sys={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
    old=raw.loc[(raw.source=='D06')&~raw.reference.str.lower().isin(excluded_ref)&~raw.system_bulk.isin(excluded_sys)]
    assert len(old)==845
    def key(v):
        return '|'.join(f'{k}={v[k]/sum(v.values()):.8f}' for k in sorted(v))
    old_comps=[json.loads(v) for v in old.composition]
    old_systems={'-'.join(sorted(c)) for c in old_comps if len(c)==3}
    old_points={key(c) for c in old_comps}
    old_refs=set(old.reference.str.lower())
    train_chem=[set(c) for c in old_comps]
    assert old_systems==set(manifest('round3/design.json')['prior_RF_ternaries'])
    assert set(design['excluded'])==old_systems|blocked|screened
    prior=read(ROOT/'round3/observations.csv')
    assert set(prior.system)==set(design['prior'])
    assert set(obs.loc[obs.wave=='prior','obs_id'])==set(prior.obs_id)
    assert set(prior.system).isdisjoint(obs.loc[obs.wave=='add','system'])
    columns=['obs_id','formula','system','originating_doi','collection','Dmm','series_id','duplicate_group']
    pd.testing.assert_frame_equal(obs.loc[obs.wave=='prior',columns].sort_values('obs_id').reset_index(drop=True),
                                  prior[columns].sort_values('obs_id').reset_index(drop=True))
    support=read(ROOT/'expansion/coverage.csv')
    old_secondary=set(support[support.kind.isin(['thresholds','support'])].system)
    checks=[]
    for s,g in obs.groupby('system'):
        doi=g.originating_doi.iat[0]
        elements=set(s.split('-'))
        status=dict(original_RF=s in old_systems,registered_exclusion=s in blocked,screened=s in screened,
                    old_superset=any(elements<=other for other in train_chem),old_ref=doi.lower() in old_refs,
                    secondary_before=s in old_secondary)
        assert not status['registered_exclusion']
        n_old=0
        exact=0
        for row in g.itertuples():
            assert row.geometry=='rod' and row.units=='mm' and row.track=='rod'
            comp={a:float(b) for a,b in re.findall(r'([A-Z][a-z]?)([0-9.]+)',row.formula)}
            assert len(comp)==3 and set(comp)==elements and min(comp.values())>0
            assert '-'.join(sorted(comp))==s
            assert np.allclose([comp[k]/sum(comp.values()) for k in s.split('-')],[row.x1,row.x2,row.x3],rtol=0,atol=1.e-12)
            assert key(comp)==row.duplicate_group
            assert row.previous_RF_point==(key(comp) in old_points)
            n_old+=int(key(comp) in old_points)
            l,h,_,_=interval(row.Dmm)
            exact+=int(l==h)
            assert row.previous_RF_source==status['old_ref'] and row.previous_RF_superset==status['old_superset']
            assert row.screened==status['screened'] and row.previous_RF_system==status['original_RF']
        novel=s not in (blocked|screened|old_systems)
        if novel: assert n_old==0
        target=novel and exact>0
        status.update(old_samples=n_old,exact=exact,n=len(g),novel=novel,target_group=target,wave='prior' if s in set(prior.system) else 'add')
        for k,v in status.items():
            if k!='registered_exclusion':
                assert census.loc[s,k]==v,(s,k,census.loc[s,k],v)
        checks.append(dict(system=s,**status))
    frame=pd.DataFrame(checks)
    for field,flag in [('systems',frame.n.gt(0)),('target',frame.target_group),('novel',frame.novel),('additional',frame.wave.eq('add'))]:
        assert set(lock[field])==set(frame.system[flag])
    assert frame.loc[frame.wave.eq('add'),'target_group'].all() and (frame.target_group&frame.wave.eq('prior')).sum()==13
    frame.to_csv(dest/'filters.csv',encoding='utf-8-sig',index=False)
    return dict(train_rows=len(old),train_ternaries=len(old_systems),registered=len(blocked),
                screened=len(screened),n_novel=int(frame.novel.sum()),n_target=int(frame.target_group.sum()),
                target_n=int(frame.loc[frame.target_group,'n'].sum()))
    
def run():
    dbase=ROOT/'round4'
    hbase=dbase/'h15'
    dest=HERE/'current'
    dest.mkdir(exist_ok=True)
    paths={}
    def read(f):
        paths[str(f.relative_to(ROOT))]=hashlib.sha256(f.read_bytes()).hexdigest()
        return pd.read_csv(f,float_precision='round_trip',low_memory=False,dtype={'Dmm':str})
    obs=read(dbase/'observations.csv')
    census=read(dbase/'systems.csv').set_index('system')
    previous=set(read(ROOT/'round3/h15/series.csv').system)
    assert obs.obs_id.is_unique and census.index.is_unique and set(obs.system)==set(census.index)
    assert not obs.duplicated(['system','duplicate_group']).any()
    for s,g in obs.groupby("system"):
        assert g.series_id.nunique()==1 and g.originating_doi.nunique()==1
        assert g.previous_RF_system.eq(census.loc[s,'original_RF']).all()
        assert g.originating_doi.eq(census.loc[s,'origin']).all()
    mask_check=validate_masks(dbase,obs,census,read,paths,dest)
    allow=read(dbase/'phases/allowlist.csv')
    reviewed=set(allow.loc[allow.scope.str.startswith('reviewed'),'system'])&set(obs.system)
    assert len(previous)==10 and previous<=reviewed and 'Al-Co-Er' not in reviewed
    checks=[];issues=[];signals=[]
    def compare(check,got,ref,keys,metrics,strict=True):
        ref=ref.set_index(keys)
        got=got.set_index(keys)
        assert got.index.is_unique and ref.index.is_unique
        if strict:assert not len(got.index.symmetric_difference(ref.index)),(check,got.index.symmetric_difference(ref.index))
        shared=got.index.intersection(ref.index)
        assert len(shared)>0
        for k in metrics:
            x=got.loc[shared,k].astype(float)
            y=ref.loc[shared,k].astype(float)
            fail=~np.isclose(x,y,rtol=0.,atol=1.e-11,equal_nan=True)
            checks.append(dict(check=check,metric=k,n=len(x),failed=int(fail.sum()),err_max=abs(x-y).max()))
            for i in x.index[fail]:issues.append(dict(check=check,metric=k,row=str(i),new=x[i],reference=y[i]))
    for label,base in [('basic',dbase),('phase',hbase),('structural',dbase/'structural'),('partial',dbase/'partial')]:
        phase=label!='basic'
        if phase:
            if label!='phase': reviewed=set(read(dbase/'phases'/(label+'_allowlist.csv')).system)&set(obs.system)
            meta=json.loads((base/'inputs.json').read_text(encoding='utf-8-sig'))
            assert set(meta['systems'])==reviewed and meta['sha256']==paths[str(Path('round4')/'phase_inputs.json')]
        idx_before=len(signals)
        pred=read(base/'predictions.csv')
        methodlist=[m for m in pred if m not in ['obs_id','system','formula','Dmm','mode']]
        assert set(pred.system)==(reviewed if phase else set(obs.system))
        if phase:
            assert set(pred['mode'])=={'core','extended','binary'}
            assert all(set(p.system)==reviewed for _,p in pred.groupby('mode'))
            assert 'H15' in methodlist
        else: orig=pred.set_index('obs_id')
        assert 'Al-Co-Er' not in set(pred.system)
        if not phase:pred['mode']='main'
        ref=read(base/('series.csv' if phase else 'series_metrics.csv'))
        if not phase:ref['mode']='main'
        rows=[]
        for mode,p in pred.groupby('mode'):
            selected=obs[obs.system.isin(p.system)]
            if phase:
                assert np.allclose(orig.loc[p.obs_id,methods],p[methods],rtol=0,atol=1.e-8,equal_nan=True)
            assert set(selected.obs_id)==set(p.obs_id)
            g=selected.merge(p[['obs_id','system','Dmm','formula']+methodlist],
                             on=['obs_id','system','Dmm','formula'],validate='one_to_one')
            assert len(g)==len(p)
            for _,sub in g.groupby('system'):
                for key in methodlist:
                    row=system(sub,key,mode,signals)
                    if row:rows.append(row)
        for j in range(idx_before,len(signals)): signals[j]['branch']=label
        x=pd.DataFrame(rows)
        assert len(x)==len(ref[ref.method.isin(methodlist)])
        compare(label,x,ref,['mode','system','method'],['n','pairs','leaders','known_leader','correct','C','hit1','hit2','rand2','hit2_lower','hit2_upper'])
        if not phase:
            wide=x.pivot(index='system',columns='method',values='C')
            compare('systems',wide.reset_index(),census.reset_index(),['system'],methods)
            counts=x.groupby('system')[['n','pairs']].first().reset_index()
            compare('counts',counts,census.reset_index(),['system'],['n','pairs'])
        sm,pr,lo=aggregate(x,census,previous,phase)
        sr=read(base/'summary.csv');br=read(base/'paired.csv')
        compare(label+'_summary',sm,sr,['subset','method'],list(sm.columns[2:]),True)
        compare(label+'_paired',pr,br,['subset','left','right','block','metric'],list(pr.columns[5:]),True)
        compare(label+'_loo',lo,read(base/'leave_out.csv'),['subset','block','metric','excluded'],['delta'])
        for suffix,frame in [('series',x),('summary',sm),('paired',pr),('loo',lo)]:
            frame.to_csv(dest/(label+'_'+suffix+'.csv'),index=False,encoding='utf-8-sig')
        print(label,sm.loc[sm.subset.isin(['main','target','core_all','core_target']) & sm.method.isin(['W','H','negP','H15','RF'])].to_string(index=False))
    pd.DataFrame(signals).sort_values('guaranteed_gap_mm',ascending=False).to_csv(dest/'worst_reversals.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(checks).to_csv(dest/'agreement.csv',index=False,encoding='utf-8-sig')
    report=dict(files=paths,filters=mask_check,rows=len(obs),systems=len(census),cells=sum(q['n'] for q in checks),
                errors=issues,passed=not issues)
    (dest/'verified.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('Verified',report['cells'],'cells. Disagreements:',len(issues))
    assert not issues,issues[:3]

if __name__=='__main__':
    run()
