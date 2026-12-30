"""Read-only audit of lit03 tables and maps. No imports from the benchmark."""
import argparse
import hashlib
import itertools
import json
import math
import statistics
from pathlib import Path
import numpy as np
import pandas as pd

LEARNED = {'M11_NN','M11_XGB','Z22_CNN','Z22_all'}
ARCHIVE = {'M11_archive_full','M11_archive_cutmix','M11_archive_mixup'}
PHYSICAL = {'PHS_Gallego','PHSS_Gallego','PHS_Gallego_gate','PHS_Bhatt_gate','PHS_Bhatt_Gallego'}
SEEDS = (20261228,20261229,20261230)
EXACT = {'gamma1','gamma2','gamma3','gamma3_clip','entropy'}
KEY = ['variant','model_id','obs_id']
MET = 'C hit2 best2 regret2 mae rmse medae bias mae5 C_exact C_tol hit2_exact hit2_tol'.split()
AREA = 'R F U R_minus_U R_minus_F'.split()
NAN = float('nan')


def read(folder, name):
    return pd.read_csv(folder/(name+'.csv'),dtype={'obs_id':str},float_precision='round_trip')


def tablecheck(got, stored, keys, cols):
    actual = got.set_index(keys, verify_integrity=True).sort_index()
    expected = stored.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(actual.index, expected.index, exact=False)
    errors = {}
    for name in cols:
        a = actual[name].to_numpy(float)
        b = expected[name].to_numpy(float)
        different = ~np.isclose(a,b,atol=1e-11,rtol=0,equal_nan=True)
        if different.any():
            i = np.nonzero(different)[0][0]
            raise ValueError(f'{name} {actual.index[i]} independent={a[i]} stored={b[i]} ({different.sum()} mismatches)')
        ok = np.isfinite(a)
        errors[name] = float(max(abs(a[ok]-b[ok]),default=0))
    return dict(rows=len(got), max_abs_error=errors)


def exact_rows(a,b,keys):
    left=a.set_index(keys,verify_integrity=True).sort_index().sort_index(axis=1)
    right=b.set_index(keys,verify_integrity=True).sort_index().sort_index(axis=1)
    pd.testing.assert_frame_equal(left,right,check_exact=True,check_dtype=False)


def audit_predictions(base,prior,out,labels,p,report):
    for path in [base,prior]:
        pd.testing.assert_frame_equal(labels,read(path,'labels'),check_exact=True)
    assert labels.obs_id.is_unique and np.isfinite(labels.low).all()
    assert not p.duplicated(KEY).any()
    assert p.groupby(['variant','model_id']).size().eq(len(labels)).all()
    lab=labels.set_index('obs_id').loc[p.obs_id]
    for a,b in [('system','system'),('series','series_id'),('source_group','source_group'),('panel','panel')]:
        assert (p[a].values==lab[b].values).all()
    assert p.status.isin(['ok','missing']).all() and np.array_equal(p.status.eq('ok'),np.isfinite(p.score))
    missing=p[p.status.eq('missing')]
    assert missing[['raw_score','score','pred_mm','p_ge5']].isna().all().all() and missing.reason.notna().all()
    report['statuses']=p.status.value_counts().to_dict()
    report['missing']=missing.groupby('model_id').size().to_dict()

    methods=out/'methods'
    fields=read(methods/'fields','predictions')
    assert set(fields.model_id)==PHYSICAL
    exact_rows(fields,p[p.model_id.isin(PHYSICAL)],KEY)
    report['physical_exact']=len(fields)
    added=PHYSICAL|LEARNED|{'Z22_clip'}|ARCHIVE
    old=p[~p.model_id.isin(added)]
    assert {'H','H15','RF'}<=set(old.model_id)
    verified=set()
    report['archived_sources']={}
    for name,path in [('base',base),('prior',prior)]:
        source=read(path,'predictions')
        source=source[source.model_id.isin(old.model_id)]
        match=old[old.model_id.isin(source.model_id)]
        exact_rows(match,source,KEY)
        verified.update(match.model_id)
        report['archived_sources'][name]=dict(rows=len(match),models=sorted(match.model_id.unique()))
    assert set(old.model_id)==verified
    report['archived_rows_exact']=len(old)
    report['archived_controls']=old[old.model_id.isin(['H','H15','RF'])].groupby('model_id').size().to_dict()
    # Check frozen outer training membership, including the 1 mm rule and the
    # digest of the ordered ID-diameter pairs. Only training responses enter it.
    records=read(out,'training_index').set_index(['fold','model_id'],verify_integrity=True)
    blocked=read(base,'training_blocked')
    assert len(records)==(labels.system.nunique()+1)*len(LEARNED)
    for (fold,k),r in records.iterrows():
        assert k in LEARNED
        f=read(base/'splits',fold)
        subset=blocked if fold=='blocked' else labels
        u=subset[subset.obs_id.isin(f.loc[f.role.eq('train'),'obs_id'])]
        if k=='Z22_CNN':
            u=u[u.low.ge(1)]
        t=labels if fold=='blocked' else labels[labels.system.eq(fold)]
        assert set(t.obs_id)==set(f.loc[f.role.eq('test'),'obs_id'])
        assert not set(u.obs_id)&set(t.obs_id) and not set(u.key)&set(t.key) and not set(u.source_group)&set(t.source_group)
        assert not any(set(h.split('-'))<=set(v.split('-')) for h in t.system.unique() for v in u.system.unique())
        assert len(u)==r.n_train and len(t)==r.n_test
        assert set(r.train_ids.split())==set(u.obs_id) and set(r.test_ids.split())==set(t.obs_id)
        payload='\n'.join(f'{i}|{y:.17g}' for i,y in zip(u.obs_id,u.low))
        assert hashlib.sha256(payload.encode()).hexdigest()==r.train_hash
        targets=[k,'Z22_clip'] if k=='Z22_CNN' else [k]
        w=p[p.model_id.isin(targets)&p.fold.eq(fold)]
        assert len(w)==len(targets)*len(t) and w.n_train.eq(len(u)).all() and w.train_hash.eq(r.train_hash).all()
    report['training_lists']=len(records)
    # Three-seed models. Recalculate standard deviations before any clipping.
    s=read(out,'seeds')
    raw=pd.concat([read(methods/folder,'seeds') for folder in ('z22','m11')],ignore_index=True)
    ids=['model_id','fold','obs_id']
    exact_rows(s,raw,ids+['seed'])
    assert set(s.model_id)==LEARNED and len(s)==len(LEARNED)*len(labels)*2*len(SEEDS)
    assert np.array_equal(s.status.eq('ok'),np.isfinite(s.pred_mm))
    new=p[p.model_id.isin(LEARNED|{'Z22_clip'})]
    assert set(new.model_id)==LEARNED|{'Z22_clip'}
    assert np.array_equal(new.variant,np.where(new.fold.eq('blocked'),'blocked','strict'))
    assert np.array_equal(new.fold,np.where(new.variant.eq('blocked'),'blocked',new.system))
    rows=[]
    for (k,fold,obs),group in s.groupby(ids):
        assert tuple(sorted(group.seed))==SEEDS
        val=group.pred_mm.tolist()
        ok=all(np.isfinite(val))
        mean=statistics.fmean(val) if ok else NAN
        sd=statistics.pstdev(val) if ok else NAN
        for model in ([k,'Z22_clip'] if k=='Z22_CNN' else [k]):
            z=max(0.,mean) if ok and model=='Z22_clip' else mean
            rows.append(dict(model_id=model,fold=fold,obs_id=obs,raw_score=z,score=z,pred_mm=z,seed_sd=sd))
    cols=['raw_score','score','pred_mm','seed_sd']
    report['seeds']=tablecheck(pd.DataFrame(rows),new,ids,cols)
    report['seeds'].update(seed_rows=len(s),models=s.model_id.nunique(),seeds=SEEDS)
    # Seven published networks per augmentation. Never average a partial panel.
    source=read(methods/'m11','author_predictions')
    assert not source.duplicated(['variant','obs_id','seed']).any()
    assert np.array_equal(source.status.eq('ok'),np.isfinite(source.pred_mm))
    dst=p[p.model_id.isin(ARCHIVE)]
    assert set(dst.model_id)==ARCHIVE and set(dst.variant)=={'diagnostic'}
    assert len(source)==len(dst)*7
    rows=[]
    for (version,obs),group in source.groupby(['variant','obs_id']):
        assert sorted(group.seed)==list(range(1,8))
        vals=group.pred_mm.to_list()
        ok=all(np.isfinite(vals))
        assert ok or all(np.isnan(vals))
        z=statistics.fmean(vals) if ok else NAN
        sd=statistics.pstdev(vals) if ok else NAN
        reason='' if ok else group.reason.fillna('unsupported').iloc[0]
        rows.append(dict(obs_id=obs,model_id='M11_archive_'+version,variant='diagnostic',
                         raw_score=z,score=z,pred_mm=z,seed_sd=sd,reason=reason))
    author=pd.DataFrame(rows)
    report['archive_models']=tablecheck(author,dst,KEY,cols)
    exact_rows(author[KEY+['reason']],dst[KEY+['reason']].fillna(''),KEY)
    report['archive_models'].update(seed_rows=len(source),covered=int(np.isfinite(author.pred_mm).sum()))


def source_maps(base,prior,out,name,strict):
    checked={}
    for folder in (base,prior,out/'methods'/'fields',out/'methods'/'z22',out/'methods'/'m11'):
        with np.load(folder/'maps'/name,allow_pickle=False) as src:
            for k in (strict|{'fractions'}).intersection(src.files):
                if k=='Z22_clip':
                    continue
                a=src[k]
                if k in checked:
                    np.testing.assert_array_equal(a,checked[k],err_msg=f'{name} {folder} {k}')
                else:
                    checked[k]=a
    checked['Z22_clip']=np.clip(checked['Z22_CNN'],0,None)
    assert set(checked)==strict|{'fractions'},(name,strict-set(checked))
    return checked


def rank(y,score,tol):
    # Each unequal pair is visited once. Enumerate admissible top-two selections.
    right=tied=wrong=0
    for i,j in itertools.combinations(range(len(y)),2):
        if y[i]==y[j]:
            continue
        if abs(score[i]-score[j])<=tol:
            tied+=1
        elif (score[i]>score[j])==(y[i]>y[j]):
            right+=1
        else:
            wrong+=1
    pairs=right+tied+wrong
    second=sorted(score, reverse=True)[1]
    forced=[y[i] for i,v in enumerate(score) if v>second+tol]
    pool=[y[i] for i,v in enumerate(score) if abs(v-second)<=tol]
    outcomes=[max(forced+list(t)) for t in itertools.combinations(pool,2-len(forced))]
    best=statistics.fmean(outcomes)
    return dict(n=len(y),leaders=y.count(max(y)),right=right,tied=tied,wrong=wrong,pairs=pairs,
                C=(right+tied/2)/pairs if pairs else NAN,hit2=outcomes.count(max(y))/len(outcomes),
                best2=best,regret2=max(y)-best,slots=2-len(forced))


def audit_metrics(out, p, report):
    series=[]
    for (var,k,sid),g in p.groupby(['variant','model_id','series']):
        y=g.low.tolist()
        score=g.score.tolist()
        covered=int(np.isfinite(score).sum())
        row=dict(variant=var,model_id=k,system=g.system.iloc[0],series=sid,source_group=g.source_group.iloc[0],
                 observed=len(g),covered=covered,full=covered==len(g))
        if row['full']:
            exact=rank(y,score,0.)
            tolerant=rank(y,score,1e-9)
            row.update(exact if k in EXACT else tolerant)
            for f in ['C','hit2']:
                row[f+'_exact']=exact[f]
                row[f+'_tol']=tolerant[f]
            if np.isfinite(g.pred_mm).all():
                err=[pred-v for pred,v in zip(g.pred_mm,y)]
                large=[abs(e) for e,v in zip(err,y) if v>=5]
                row.update(mae=statistics.fmean(map(abs,err)),rmse=math.sqrt(statistics.fmean(e**2 for e in err)),
                           bias=statistics.fmean(err),medae=statistics.median(map(abs,err)),
                           mae5=statistics.fmean(large) if large else NAN)
        series.append(row)
    t=pd.DataFrame(series)
    keys=['variant','model_id']
    report['series']=tablecheck(t,read(out,'by_series'),keys+['series'],MET+
            'observed covered full n pairs leaders right tied wrong slots'.split())
    bysys=t[t.full].groupby(keys+['system'])
    by=bysys[MET].mean()
    counts=['n','pairs','right','wrong','tied']
    by[counts]=bysys[counts].sum()
    by['series']=bysys.size()
    report['by_system']=tablecheck(by.reset_index(),read(out,'by_system'),keys+['system'],MET+counts+['series'])
    sums=[]
    for (var,k),g in t.groupby(keys):
        valid=g[g.full]
        pairs=valid.pairs.sum()
        row=dict(variant=var,model_id=k,points=g.covered.sum(),complete_points=valid.n.sum(),systems=valid.system.nunique(),
                 series=len(valid),sources=valid.source_group.nunique(),pairs=pairs,full=g.full.all(),
                 micro_C=(valid.right.sum()+valid.tied.sum()/2)/pairs if pairs else NAN)
        for f in MET:
            vals=[statistics.fmean(v) for _,v in valid.dropna(subset=[f]).groupby('system')[f]]
            row[f]=statistics.fmean(vals) if vals else NAN
        sums.append(row)
    report['macro']=tablecheck(pd.DataFrame(sums),read(out,'summary'),keys,
                    MET+'points complete_points systems series sources pairs full micro_C'.split())


def audit_maps(base,prior,out,p,report):
    rows=[]
    missing=[]
    grid_count=0
    checked=0
    max_err=0.
    for system,data in p[p.variant.eq('strict')].groupby('system'):
        for n in [100,200,400]:
            fn=f'{system}_{n}.npz'
            reference=source_maps(base,prior,out,fn,set(data.model_id))
            with np.load(out/'maps'/fn,allow_pickle=False) as maps:
                grid_count+=1
                x=maps['fractions']
                np.testing.assert_array_equal(x,reference['fractions'])
                assert x.shape==(n*n,3) and np.min(x)>0 and np.allclose(x.sum(1),1,atol=1e-12,rtol=0)
                for k,g in data.groupby('model_id'):
                    v=maps[k].astype(float)
                    np.testing.assert_array_equal(v,reference[k],err_msg=f'{fn} {k}')
                    assert v.shape==(n*n,)
                    complete=np.isfinite(v).all()
                    if complete:
                        checked+=1
                    else:
                        missing.append(dict(system=system,cells=n*n,model_id=k,valid_area=np.isfinite(v).sum()/(n*n)))
                    tol=0. if k in EXACT else 1e-9
                    for sid,h in g.groupby('series'):
                        y=h.low.to_numpy()
                        s=h.score.to_numpy()
                        if not np.isfinite(s).all():
                            continue
                        for mode,z in [('area',v),('list',s)]:
                            if (mode=='area' and not complete) or (mode=='list' and n!=200):
                                continue
                            order=np.sort(z)[::-1]
                            for q in [.05,.1,.2,.3,.5,1.]:
                                target=q*len(z)
                                cut=order[math.ceil(target)-1] if q<1 else -math.inf
                                count=(z>cut+tol).sum()
                                tie=((z>=cut-tol)&(z<=cut+tol)).sum()
                                weight=(target-count)/tie if tie else 1.
                                assert -1e-10<=weight<=1+1e-10
                                max_err=max(max_err,float(abs((count+tie*weight)/len(z)-q)))
                                a=np.array([1. if u>cut+tol else 0. if u<cut-tol else weight for u in s])
                                U=statistics.fmean(a)
                                for threshold in [2,5,10]:
                                    pos=y>=threshold
                                    R=statistics.fmean(a[pos]) if pos.any() else NAN
                                    F=statistics.fmean(a[~pos]) if (~pos).any() else NAN
                                    rows.append(dict(system=system,series=sid,cells=n*n,mode=mode,q=q,
                                        model_id=k,threshold=threshold,n=len(y),good=pos.sum(),cut=cut,
                                        boundary_weight=weight,U=U,R=R,F=F,R_minus_U=R-U if not pos.all() else NAN,R_minus_F=R-F))
    t=pd.DataFrame(rows)
    keys=['cells','mode','q','threshold','model_id']
    report['areas']=tablecheck(t,read(out,'area'),keys+['system','series'],AREA+['n','good','cut','boundary_weight'])
    report['areas'].update(grids=grid_count,complete_maps=checked,max_budget_error=max_err,
                          primary_rows=len(t.query("mode=='area' and cells==40000 and q==0.2 and threshold==5")))
    report['partial_maps']=tablecheck(pd.DataFrame(missing,columns=['system','cells','model_id','valid_area']),read(out,'area_missing'),
                                        ['system','cells','model_id'],['valid_area'])
    systems=t.groupby(keys+['system'])[AREA].mean().reset_index()
    g=systems.groupby(keys)
    sums=g[AREA].mean()
    sums['systems']=g.size()
    sums['positive']=g.R.count()
    report['area_macro']=tablecheck(sums.reset_index(),read(out,'area_summary'),keys,AREA+['systems','positive'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['base','prior','out','json']:
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    report=dict(base=str(args.base),prior=str(args.prior),out=str(args.out),passed=False)
    labels=read(args.out,'labels')
    p=read(args.out,'predictions')
    audit_predictions(args.base,args.prior,args.out,labels,p,report)
    merged=p.merge(labels[['obs_id','low']],on='obs_id',how='left',validate='many_to_one')
    audit_metrics(args.out,merged,report)
    audit_maps(args.base,args.prior,args.out,merged,report)
    report['passed']=True
    args.json.parent.mkdir(parents=True,exist_ok=True)
    args.json.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('PASS',len(p),'predictions',report['areas']['rows'],'area rows',args.json)


if __name__=='__main__':
    main()
