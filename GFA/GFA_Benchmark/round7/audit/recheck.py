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
LA='Al-C-La'
ND='Al-Fe-Nd'
BAN={ND,'B-Fe-Y','B-Co-Ta','Cu-Ga-La'}
ML=['RF','RF_P','RF_PW','RF_PH','RF_PWH','RF_Pfixed','RF_Prandom','RF_frac','ET','Linear','HGB']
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

def aggregate(df):
    sums=[];tests=[];loo=[]
    for label,f in df.groupby('mode'):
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
    lock=manifest('round7/locked.json')
    design=manifest('round7/design.json')
    for file,record in [('design',design),('locked',lock),('phase_inputs',manifest('round7/phase_inputs.json'))]:
        assert paths[str(Path('round7')/(file+'.json'))]==(db/(file+'.sha256')).read_text().strip()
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
    support=read(ROOT/'expansion/coverage.csv')
    old_secondary=set(support.loc[support.kind.isin(['thresholds','support']),'system'])
    denied=old_systems|blocked|screened|old_secondary|BAN
    assert denied==set(design['excluded']) and 'B-Co-Ta' in denied
    prev=read(ROOT/'round6/observations.csv').set_index('obs_id')
    now=obs.set_index('obs_id')
    previous=set(prev.system)-{LA}
    assert previous==set(design['kept']) and len(previous)==14 and len(prev)==203
    assert set(prev.index)<=set(now.index)
    cols=['formula','system','series_id','duplicate_group','originating_doi','x1','x2','x3']
    pd.testing.assert_frame_equal(prev[cols],now.loc[prev.index,cols])
    changed=prev.Dmm.map(interval)!=now.loc[prev.index,'Dmm'].map(interval)
    assert list(prev.loc[changed,'formula'])==['La67.5Al22.5C10']
    assert list(prev.loc[changed,'Dmm'])==['>=2'] and list(now.loc[prev.index[changed],'Dmm'])==['2']
    adds=now.loc[list(set(now.index)-set(prev.index))]
    assert dict(zip(adds.formula,adds.Dmm))=={'Mg57Ni26La17':'2','Mg69Ni15La16':'<1'}
    # Check raw secondary readings of 36 table rows, untouched chart categories and two additional Tg.
    assert obs.formula.is_unique
    zz=obs.set_index('formula')
    t1=read(db/'tables.csv')
    assert len(t1)==36
    cols=['formula','Dmm','Tg_K','Tx_K','Tm_K','Tl_K','deltaTx_K']
    streams=[]
    for name,file in [('LaC','zhang/Intermetallics_T1.csv'),('LaGa','zhang/JNCS_T1.csv'),('Mg','magnesium/table1.csv')]:
        d=read(db/file)
        if name=='Mg':
            d=d[d.alloy_group=='La'].rename(columns={'Dc_mm':'Dmm'})
            assert not set(d.loc[d.kind=='ribbon_estimate','formula'])&set(zz.index)
        streams.append(d[cols].assign(paper=name))
    co=read(db/'cobalt/thermal.csv')
    ct=co[co.locator=='Table 1'].rename(columns={'dc_mm':'Dmm','dTx_printed_K':'deltaTx_K'}).copy()
    ct['paper']=ct.pdf.map({'lai2019.pdf':'Mo','lai2020.pdf':'W','dun2012.pdf':'Nb'})
    streams.append(ct[cols+['paper']])
    for row in co[co.locator=='Table 2'].itertuples():assert zz.loc[row.formula,'Tg']==row.Tg_K
    obsco=read(db/'cobalt/observations_checked.csv')
    for q in obsco.itertuples():assert interval(q.Dmm_read)==interval(zz.loc[q.formula,'Dmm'])
    chart=read(db/'zhang/comparison24.csv')
    for q in chart.itertuples():
        label=str(q.Dmm) if q.explicit_dc else '>='+str(q.Dmm)
        assert interval(label)==interval(zz.loc[q.formula,'Dmm'])
    readtables=pd.concat(streams,ignore_index=True)
    assert len(readtables)==36
    assert set(zip(readtables.paper,readtables.formula))==set(zip(t1.paper,t1.formula))
    reviewed=[]
    for r in t1.itertuples():
        entry=readtables[(readtables.formula==r.formula)&(readtables.paper==r.paper)].iloc[0]
        assert interval(r.Dmm)==interval(entry.Dmm)
        temps=[r.Tg,r.Tx,r.Tm,r.Tl,r.delta_printed]
        assert np.allclose(temps,entry[cols[2:]].astype(float),equal_nan=True)
        if r.status in ('rod','upper'):
            row=zz.loc[r.formula]
            assert row.Dc_uncertainty_mm==.1 if r.paper=='Nb' else pd.isna(row.Dc_uncertainty_mm)
            assert interval(row.Dmm)==interval(r.Dmm)
            assert int(row.page)==r.journal_page and row.pdf_page==r.pdf_page
            assert np.allclose(temps,[row.Tg,row.Tx,row.Tm,row.Tl,row.delta_printed],equal_nan=True)
        if r.status in ('quaternary','ribbon'):assert r.formula not in zz.index
        reviewed.append(dict(source=r.paper,formula=r.formula,Dmm=r.Dmm,match=True,status=r.status))
    pd.DataFrame(reviewed).to_csv(dest/'tables.csv',index=False,encoding='utf-8-sig')
    take=obs[obs.system==LA]
    assert count(take)==6 and len(take)==24 and (take.low==take.high).sum()==5
    assert count(obs[obs.system=='La-Mg-Ni'])==15
    checks=[]
    for s,g in obs.groupby('system'):
        assert s not in denied
        doi=g.originating_doi.iat[0]
        elements=set(s.split('-'))
        superset=any(elements<=other for other in train_chem)
        assert doi.lower() not in old_refs
        for row in g.itertuples():
            assert row.geometry=='rod' and row.units=='mm' and row.track=='rod'
            comp={a:float(b) for a,b in re.findall(r'([A-Z][a-z]?)([0-9.]+)',row.formula)}
            assert len(comp)==3 and set(comp)==elements and min(comp.values())>0
            assert '-'.join(sorted(comp))==s
            assert np.allclose([comp[k]/sum(comp.values()) for k in s.split('-')],[row.x1,row.x2,row.x3],rtol=0,atol=1.e-12)
            assert key(comp)==row.duplicate_group and key(comp) not in old_points
            assert not any([row.previous_RF_point,row.previous_RF_system,row.previous_RF_source,row.screened])
            assert row.previous_RF_superset==superset
            tier='kept' if s in previous else 'new' if s==LA else 'unexpected'
            assert row.tier==tier and row.target_group==(s!=ND)
        values=g[g.tier!='sensitivity']
        status=dict(tier=values.tier.iat[0],origin=doi,old_superset=superset,n=len(values),
                    exact=sum(interval(t)[0]==interval(t)[1] for t in values.Dmm),
                    pairs=count(values),target_group=s!=ND)
        assert status['n']>=5 and status['exact']>0 and status['pairs']>=3
        for k,v in status.items():assert census.loc[s,k]==v,(s,k,census.loc[s,k],v)
        checks.append(dict(system=s,**status))
    frame=pd.DataFrame(checks)
    assert set(lock['systems'])==set(frame.system)==previous|{LA}
    assert set(lock['target'])==set(design['primary'])==previous|{LA}
    assert len(obs)==205 and int((obs.low==obs.high).sum())==161 and frame.pairs.sum()==970 and obs.originating_doi.nunique()==13
    frame.to_csv(dest/'filters.csv',encoding='utf-8-sig',index=False)
    target=obs[obs.system.isin(previous|{LA})].set_index('obs_id')
    exact=target.low.eq(target.high)&target.low.gt(0)
    splits=manifest('round7/folds.json')
    assert len(splits)==45
    seeds={f['seed'] for f in splits}
    assert len(seeds)==3
    audit=[];expected=set()
    for seed in seeds:
        seq=[f for f in splits if f['seed']==seed]
        assert set(f['fold'] for f in seq)==set(range(15))
        seen=set()
        for fold in seq:
            train,test=map(set,(fold['train'],fold['test']))
            assert len(test)==len(fold['test']) and len(train)==len(fold['train'])
            assert not train&test and not seen&test
            assert train|test<=set(target.index)
            seen|=test
            a,b=target.loc[list(train)],target.loc[list(test)]
            assert b.system.nunique()==1 and b.originating_doi.nunique()==1
            article=b.originating_doi.iat[0];sys=b.system.iat[0]
            assert test==set(target.index[target.system==sys])
            assert train==set(target.index[exact&target.originating_doi.ne(article)&target.system.ne(sys)])
            assert not (set(a.system)&set(b.system) or set(a.originating_doi)&set(b.originating_doi))
            assert not (set(a.system)|set(b.system))&(denied|{ND,'B-Co-Ta'})
            audit.append(dict(seed=seed,fold=fold['fold'],system=sys,origin=article,training=len(a),test=len(b),
                              excluded_article_count=int((exact&target.originating_doi.eq(article)&target.system.ne(sys)).sum()),
                              train_chem=a.system.nunique(),train_publications=a.originating_doi.nunique(),
                              chemistry_overlap=0,publication_overlap=0,forbidden_rows=0))
            expected.update((seed,fold['fold'],k) for k in test)
        assert seen==set(target.index)
    pd.DataFrame(audit).sort_values(['seed','fold']).to_csv(dest/'folds.csv',index=False,encoding='utf-8-sig')
    print('Validated 205 eligible observations, all 36 table entries and 45 folds')
    individual=read(db/'individual_predictions.csv')
    assert len(individual)==len(ML)*len(expected) and set(individual.method)==set(ML)
    for m,g in individual.groupby('method'):
        assert set(zip(g.seed,g.fold,g.obs_id))==expected and not g.duplicated(['seed','obs_id']).any()
    seedscores=individual.pivot(index=['obs_id','method'],columns='seed',values='prediction')
    estimates=seedscores.mean(axis=1,skipna=False).unstack()
    info=dict(train_rows=len(old),train_ternaries=len(old_systems),registered=len(blocked),screened=len(screened),
              previous_secondary=len(old_secondary),target_systems=target.system.nunique(),target_n=len(target),target_exact=int(exact.sum()),
              n_folds=len(audit),train_test_intersections=0,predictions_checked=len(individual))
    return info,estimates

def count(g):
    lim=[interval(v) for v in g.Dmm]
    return sum(ordered(a,b) or ordered(b,a) for a,b in combinations(lim,2))

def variants(d):
    t=d.copy()
    total=t.groupby('system').size()
    eq=t[t.Dmm.map(lambda x:interval(x)[0]==interval(x)[1])]
    good={s for s,g in eq.groupby('system') if len(g)>=5 and count(g)>=3}
    all_exact={s for s,g in eq.groupby('system') if len(g)==total[s]}
    mapped=t.copy()
    mask=(mapped.system==LA)
    mapped.loc[mask,'high']=mapped.loc[mask,'low']
    mapped.loc[mask,'Dmm']=mapped.loc[mask,'low'].astype(int).astype(str)
    assert count(mapped[mask])==161
    # Exclusion flags taken directly from independently transcribed map locations.
    cobalt=pd.read_csv(HERE.parent/'cobalt/observations_checked.csv')
    eligible=~t.formula.isin(cobalt.loc[~cobalt.in_method_range,'formula'])
    assert sum(~eligible)==8
    laok=(t.system!=LA)|(t.low==t.high)
    magnesium=t.formula!='Mg69Ni15La16'
    wo_mo=t.formula!='Co64Mo22B14'
    wo_w=~t.formula.isin(['Co63W21B16','Co56W28B16'])
    return dict(target=t,map=mapped,LaT1=t[laok],no_Mg6=t[magnesium],T1_rod=t[magnesium&laok],
                no_MoTEM=t[wo_mo],no_WFig4=t[wo_w],no_both=t[wo_mo&wo_w],ranges=t[eligible],
                strict_checks=t[eligible&wo_mo&wo_w&laok&magnesium],
                kept14=t[t.system!=LA],only_articles=t[~t.originating_doi.str.lower().str.startswith(('us','cn'))],
                no_supersets=t[~t.previous_RF_superset],no_YbZn=t[t.system!='Mg-Yb-Zn'],
                no_bounds_in_original=t[t.system.isin(all_exact)],ten_or_more=t[t.system.isin(total.index[total>=10])],
                exact_retest=eq[eq.system.isin(good)])

def run():
    db=ROOT/'round7'
    dest=HERE/'current';dest.mkdir(exist_ok=True)
    paths={}
    def read(f):
        paths[str(f.relative_to(ROOT))]=hashlib.sha256(f.read_bytes()).hexdigest()
        return pd.read_csv(f,float_precision='round_trip',low_memory=False,dtype={'Dmm':str})
    obs=read(db/'observations.csv')
    census=read(db/'coverage.csv').set_index('system')
    assert obs.obs_id.is_unique and census.index.is_unique and set(obs.system)==set(census.index)
    assert obs.duplicate_group.is_unique
    for s,g in obs.groupby("system"):
        assert g.series_id.nunique()==1 and g.originating_doi.nunique()==1
    mask_check,ml=validate_masks(db,obs,census,read,paths,dest)
    print('Filters and folds',mask_check)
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
    pred=read(db/'predictions.csv')
    assert set(obs.obs_id)==set(pred.obs_id)
    phys=[m for m in pred if m not in ['obs_id','system','formula','Dmm','tier']+ML]
    fields=['obs_id','system','Dmm','formula','tier']
    data=obs.merge(pred,on=fields,validate='one_to_one')
    assert len(data)==len(obs)
    compare('ml',ml.reset_index(),data[data.system!=ND],['obs_id'],ML)
    prev=read(ROOT/'round6/predictions.csv')
    compare('prior',data[data.obs_id.isin(prev.obs_id)],prev,['obs_id'],phys)
    variants7=variants(data)
    rows=[];counts=[]
    for tag,u in variants7.items():
        for s,g in u.groupby('system'):
            counts.append(dict(subset=tag,system=s,n=len(g),exact=int((g.low==g.high).sum()),pairs=count(g)))
            for meth in (phys+ML if tag=='target' else phys):
                row=system(g,meth,tag,signals)
                if row:rows.append(row)
    x=pd.DataFrame(rows)
    ref=read(db/'series_metrics.csv')
    compare('counts',pd.DataFrame(counts),read(db/'counts.csv'),['subset','system'],['n','exact','pairs'])
    compare('series',x.rename(columns={'mode':'subset'}),ref,['subset','system','method'],['n','pairs','leaders','known_leader','correct','C','hit1','hit2','rand2','hit2_lower','hit2_upper'])
    sm,pr,lo=aggregate(x)
    compare('summary',sm,read(db/'summary.csv'),['subset','method'],list(sm.columns[2:]))
    compare('paired',pr,read(db/'paired.csv'),['subset','left','right','block','metric'],list(pr.columns[5:]))
    compare('loo',lo,read(db/'leave_out.csv'),['subset','block','metric','excluded'],['delta'])
    for suffix,frame in [('series',x),('summary',sm),('paired',pr),('loo',lo),('counts',pd.DataFrame(counts))]:
        frame.to_csv(dest/(suffix+'.csv'),index=False,encoding='utf-8-sig')
    print(sm.loc[sm.subset.isin(['target','map','kept14']) & sm.method.isin(['W','H','negP','RF'])].to_string(index=False))
    for label in ['h15','structural','partial']:
        base=db/label
        allow=read(ROOT/'round5/phases/allowlist.csv' if label=='h15' else ROOT/('round6' if label=='structural' else 'round4')/'phases'/(label+'_allowlist.csv'))
        if label=='h15':allow=allow[allow.scope.str.startswith('reviewed')]
        reviewed=set(allow.system)&set(obs.system)
        meta=json.loads((base/'inputs.json').read_text(encoding='utf-8-sig'))
        assert set(meta['systems'])==reviewed and meta['sha256']==paths[str(Path('round7')/'phase_inputs.json')]
        start=len(signals)
        phase=read(base/'predictions.csv')
        methods=[m for m in phase if m not in ['obs_id','system','formula','Dmm','mode']]
        assert 'H15' in methods and set(phase['mode'])=={'core','extended','binary'}
        rows=[]
        for mode,p in phase.groupby('mode'):
            assert set(p.system)==reviewed
            g=obs[obs.system.isin(reviewed)].merge(p,on=['obs_id','system','Dmm','formula'],validate='one_to_one')
            assert len(g)==len(p)==len(obs[obs.system.isin(reviewed)])
            common=['W','H','negP','entropy']
            assert np.allclose(data.set_index('obs_id').loc[p.obs_id,common],p[common],rtol=0,atol=1.e-8,equal_nan=True)
            for _,sub in g.groupby('system'):
                for key in methods:
                    row=system(sub,key,mode,signals)
                    if row:rows.append(row)
        for j in range(start,len(signals)):signals[j]['branch']=label
        pf=pd.DataFrame(rows)
        compare(label,pf,read(base/'series.csv'),['mode','system','method'],['n','pairs','leaders','known_leader','correct','C','hit1','hit2','rand2','hit2_lower','hit2_upper'])
        u=pd.concat([pf.assign(mode=pf['mode']+'_primary'),pf[pf.system!=LA].assign(mode=pf.loc[pf.system!=LA,'mode']+'_kept')],ignore_index=True)
        sm,pr,lo=aggregate(u)
        compare(label+'_summary',sm,read(base/'summary.csv'),['subset','method'],list(sm.columns[2:]))
        compare(label+'_paired',pr,read(base/'paired.csv'),['subset','left','right','block','metric'],list(pr.columns[5:]))
        compare(label+'_loo',lo,read(base/'leave_out.csv'),['subset','block','metric','excluded'],['delta'])
        for suffix,frame in [('series',pf),('summary',sm),('paired',pr),('loo',lo)]:
            frame.to_csv(dest/(label+'_'+suffix+'.csv'),index=False,encoding='utf-8-sig')
        print(label,sm.loc[(sm.subset=='core_primary') & sm.method.isin(['H','H15'])].to_string(index=False))
    pd.DataFrame(signals).sort_values('guaranteed_gap_mm',ascending=False).to_csv(dest/'worst_reversals.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(checks).to_csv(dest/'agreement.csv',index=False,encoding='utf-8-sig')
    report=dict(files=paths,filters=mask_check,rows=len(obs),systems=len(census),cells=sum(q['n'] for q in checks),
                errors=issues,passed=not issues)
    (dest/'verified.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('Verified',report['cells'],'cells. Disagreements:',len(issues))
    assert not issues,issues[:3]

if __name__=='__main__':
    run()
