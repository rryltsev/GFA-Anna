"""Read-only audit of lit02 tables and maps. No imports from the benchmark."""
import argparse
import itertools
import json
import math
import statistics
from pathlib import Path
import numpy as np
import pandas as pd

GEO = {'M12_phys5','M12_phys22','M12_random5','M12_random22','CTRL_S4_RF'}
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


def audit_predictions(base, out, labels, p, report):
    # The archived rows must agree field by field, including missingness.
    pd.testing.assert_frame_equal(labels, read(base,'labels'), check_exact=True)
    assert labels.obs_id.is_unique and np.isfinite(labels.low).all()
    source = read(base,'predictions').set_index(KEY,verify_integrity=True)
    dst = p.set_index(KEY,verify_integrity=True)
    old = dst.index.intersection(source.index)
    pd.testing.assert_frame_equal(dst.loc[old],source.loc[old],check_exact=True)
    report['archived_rows_exact'] = len(old)
    report['archived_controls'] = {}
    for k in ('H','H15','RF'):
        shape = len(source.xs(k,level=1))
        assert shape == len(dst.xs(k,level=1)) == (old.get_level_values(1)==k).sum()
        report['archived_controls'][k] = shape
    assert p.groupby(['variant','model_id']).size().eq(len(labels)).all()
    lab = labels.set_index('obs_id').loc[p.obs_id]
    for a,b in [('system','system'),('series','series_id'),('source_group','source_group')]:
        assert (p[a].values == lab[b].values).all()
    expected = read(out,'expected_predictions').set_index(KEY,verify_integrity=True)
    pd.testing.assert_frame_equal(dst,expected.loc[dst.index],check_exact=True,check_dtype=False)
    none = expected.drop(dst.index)
    assert len(none)==4*len(labels)
    assert set(none.index)==set(itertools.product(['strict','blocked'],['Z22','M11'],labels.obs_id))
    assert none.status.eq('unavailable').all() and none.reason.notna().all()
    fields = ['raw_score','score','pred_mm','p_ge5']
    assert none[fields].isna().all().all()
    assert p.status.isin(['ok','missing']).all() and np.array_equal(p.status.eq('ok'),np.isfinite(p.score))
    missing = p[p.status.eq('missing')]
    assert missing[fields].isna().all().all() and missing.reason.notna().all()
    report['statuses'] = expected.status.value_counts().to_dict()
    report['missing'] = missing.groupby('model_id').size().to_dict()
    s = read(out,'seeds')
    ids = ['model_id','fold','obs_id']
    assert s.status.isin(['ok','missing']).all() and np.array_equal(s.status.eq('ok'),np.isfinite(s.pred_mm))
    assert s[s.status.eq('missing')].reason.notna().all()
    assert set(s.model_id) >= GEO
    new = dst.drop(old).reset_index()
    assert set(new.model_id)==set(s.model_id)
    diagnostic = new.model_id.eq('M08_mat2vec')
    assert np.array_equal(diagnostic,new.variant.str.startswith('diagnostic'))
    assert np.array_equal(new.fold,np.where(new.variant.str.endswith('blocked'),'blocked',new.system))
    assert len(new)==len(labels)*2*s.model_id.nunique()
    if p.snapshot.eq('R9').all():assert new.status.eq('ok').all()
    rows = []
    for key,group in s.groupby(ids):
        assert tuple(sorted(group.seed)) == SEEDS
        v = group.pred_mm.tolist()
        if not np.isfinite(v).all():
            rows.append(dict(zip(ids,key),raw_score=NAN,score=NAN,pred_mm=NAN,seed_sd=NAN))
            continue
        pred = statistics.geometric_mean(v) if key[0] in GEO else statistics.fmean(v)
        rows.append(dict(zip(ids,key),raw_score=pred,score=pred,pred_mm=pred,seed_sd=statistics.pstdev(v)))
    report['seeds'] = tablecheck(pd.DataFrame(rows),new,ids,['raw_score','score','pred_mm','seed_sd'])
    report['seeds'].update(seed_rows=len(s),models=s.model_id.nunique(),geometric=sorted(GEO),seeds=SEEDS)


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


def audit_maps(out,p,report):
    rows=[]
    missing=[]
    grid_count=0
    checked=0
    max_err=0.
    for system,data in p[p.variant.eq('strict')].groupby('system'):
        for n in [100,200,400]:
            with np.load(out/'maps'/f'{system}_{n}.npz',allow_pickle=False) as maps:
                grid_count+=1
                x=maps['fractions']
                assert x.shape==(n*n,3) and np.min(x)>0 and np.allclose(x.sum(1),1,atol=1e-12,rtol=0)
                for k,g in data.groupby('model_id'):
                    v=maps[k].astype(float)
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
    report['partial_maps']=tablecheck(pd.DataFrame(missing),read(out,'area_missing'),
                                        ['system','cells','model_id'],['valid_area'])
    systems=t.groupby(keys+['system'])[AREA].mean().reset_index()
    g=systems.groupby(keys)
    sums=g[AREA].mean()
    sums['systems']=g.size()
    sums['positive']=g.R.count()
    report['area_macro']=tablecheck(sums.reset_index(),read(out,'area_summary'),keys,AREA+['systems','positive'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['base','out','json']:
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    report=dict(base=str(args.base),out=str(args.out),passed=False)
    labels=read(args.out,'labels')
    p=read(args.out,'predictions')
    audit_predictions(args.base,args.out,labels,p,report)
    merged=p.merge(labels[['obs_id','low']],on='obs_id',how='left',validate='many_to_one')
    audit_metrics(args.out,merged,report)
    audit_maps(args.out,merged,report)
    report['passed']=True
    args.json.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('PASS',len(p),'predictions',report['areas']['rows'],'area rows',args.json)


if __name__=='__main__':
    main()
