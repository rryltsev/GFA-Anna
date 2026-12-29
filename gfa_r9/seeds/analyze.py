"""Summarise all predeclared Ward initialisations. No model selection or calibration."""
from time import perf_counter
import numpy as np
import pandas as pd
from train import BASE,HERE,SEEDS,ORIGINAL,CONTROL,NEW,PROBS,fit,read,write,dump,js,sha
import metrics

FIELDS = {'C':1,'hit2':1,'regret2':-1,'mae':-1,'rmse':-1,'micro_C':1}
KEYS = ['variant','fold','obs_id','system','series','source_group','panel']
EPS = 1.e-12


def make_groups():
    groups = [('H','H',()),('original_three','original',ORIGINAL)]
    groups.extend((f'original_{s}','original_single',(s,)) for s in ORIGINAL)
    groups.extend((f'seed_{s}','single',(s,)) for s in NEW)
    groups.extend((f'T{i//3+1:02d}','triple',NEW[i:i+3]) for i in range(0,len(NEW),3))
    assert tuple(s for _,k,g in groups if k=='triple' for s in g)==NEW
    return groups


def forecasts(d,groups):
    current = read(HERE/'ward_predictions.csv')
    source = read(BASE/'ward_seeds.csv').query('model_id=="D05_Ward"')
    reference = read(BASE/'predictions.csv')
    prior = reference[reference.model_id==fit.MAIN].set_index(['variant','obs_id']).score
    assert set(current.seed)==set(SEEDS) and set(source.seed)==set(ORIGINAL)
    z = pd.concat([source,current[current.seed!=CONTROL]])
    idx = z.pivot(index=KEYS,columns='seed',values='score')
    assert idx.shape==(2*len(d),len(ORIGINAL)+len(NEW)) and np.isfinite(idx.values).all()
    orig = reference[reference.model_id=='H'][KEYS+['score','pred_mm']].copy()
    assert len(orig)==len(idx) and np.isfinite(orig[['score','pred_mm']]).all().all()
    parts = []
    for key,kind,seeds in groups:
        if key=='H':
            df = orig.copy()
        else:
            df = idx.index.to_frame(index=False)
            df['score'] = df['pred_mm'] = idx.loc[:,list(seeds)].values.mean(1)
            if key=='original_three':
                compare = df.set_index(['variant','obs_id']).loc[prior.index,'score'].to_numpy()
                np.testing.assert_allclose(compare,prior.to_numpy(),rtol=0,atol=1.e-14)
        df['model_id'] = key
        df['group'] = kind
        df['observed_mm'] = df.obs_id.map(d.low)
        assert np.isfinite(df.observed_mm).all()
        parts.append(df)
    return pd.concat(parts,ignore_index=True)


def spread(summary,by_system=False):
    rows = []
    strata = ['variant','system'] if by_system else ['variant']
    for stratum,frame in summary.groupby(strata):
        for group in ('single','triple'):
            trials = frame[frame.group==group]
            assert len(trials)==(30 if group=='single' else 10)
            for key,direction in FIELDS.items():
                if key not in trials.columns: continue
                v = trials[key].to_numpy()
                assert np.isfinite(v).all()
                line = dict(zip(strata,stratum))
                line.update(group=group,metric=key,n=len(v),mean=v.mean(),sd=v.std(ddof=1),
                            minimum=v.min(),q05=np.quantile(v,.05),median=np.median(v),
                            q95=np.quantile(v,.95),maximum=v.max())
                for ref in ('H','original_three'):
                    baseline = frame.loc[frame.model_id==ref,key].item()
                    goodness = direction*(v-baseline)
                    line.update({ref:baseline,'delta_vs_'+ref:v.mean()-baseline,
                                 'better_'+ref:int(sum(goodness>EPS)),
                                 'equal_'+ref:int(sum(abs(goodness)<=EPS)),
                                 'worse_'+ref:int(sum(goodness< -EPS))})
                rows.append(line)
    return pd.DataFrame(rows)


def pairs(predictions,tol):
    # Distinct measured outcomes only. Score ordering, not calibrated millimetres, defines ranking.
    pair_rows,obs_rows,checks = [],[],[]
    for (variant,system,series),df in predictions.groupby(['variant','system','series']):
        keys = ['obs_id','observed_mm']
        score = df.pivot(index=keys,columns='model_id',values='score')
        y = score.index.get_level_values('observed_mm').to_numpy()
        ids = score.index.get_level_values('obs_id').to_numpy()
        mm = df.pivot(index=keys,columns='model_id',values='pred_mm').loc[score.index]
        i,j = np.where(y[:,None]<y)
        h = score.H.values[j]-score.H.values[i]
        ref = score.original_three.values[j]-score.original_three.values[i]
        for group in ('single','triple'):
            trials = list(df.loc[df.group==group,'model_id'].unique())
            a = score[trials].to_numpy()
            delta = a[j] - a[i]
            right = (delta>tol).sum(axis=1)
            wrong = (delta< -tol).sum(axis=1)
            tied = (abs(delta)<=tol).sum(axis=1)
            assert np.all(right+wrong+tied==len(trials))
            top = np.zeros_like(a)
            for k,t in enumerate(trials):
                fixed,bound,slots = metrics.parts(a[:,k],2,tol)
                top[fixed,k] = 1
                top[bound,k] = slots/len(bound)
                checks.append(dict(variant=variant,system=system,series=series,model_id=t,
                                   C=((delta[:,k]>tol).sum()+.5*(abs(delta[:,k])<=tol).sum())/len(i)))
            assert np.allclose(top.sum(axis=0),2.)
            common = dict(variant=variant,system=system,series=series,group=group,n_trials=len(trials))
            for r,(u,v) in enumerate(zip(i,j)):
                pair_rows.append(dict(**common,lower_id=ids[u],higher_id=ids[v],lower_mm=y[u],higher_mm=y[v],
                                      right=right[r],tied=tied[r],wrong=wrong[r],
                                      sign_flip=bool(right[r] and wrong[r]),
                                      H_relation=int(np.sign(h[r])) if abs(h[r])>tol else 0,
                                      original_relation=int(np.sign(ref[r])) if abs(ref[r])>tol else 0))
            for r,obs in enumerate(ids):
                obs_rows.append(dict(**common,obs_id=obs,observed_mm=y[r],H_mm=mm.H.iloc[r],
                                     original_three_mm=mm.original_three.iloc[r],mean_mm=a[r].mean(),
                                     sd_mm=a[r].std(ddof=1),minimum_mm=a[r].min(),maximum_mm=a[r].max(),
                                     top2_frequency=top[r].mean()))
    return pd.DataFrame(pair_rows),pd.DataFrame(obs_rows),pd.DataFrame(checks)


def audit():
    doc = js(HERE/'training.json')
    for rel,h in doc['input_sha256'].items():
        assert sha(fit.L/rel)==h,rel
    for rel,h in doc['output_sha256'].items():
        assert sha(HERE/rel)==h,rel
    assert doc['replay_identical']==11 and doc['max_export_error']<1.e-10
    assert doc['new']==list(NEW) and doc['original']==list(ORIGINAL)
    return doc


def main():
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    start = perf_counter()
    doc = audit()
    groups = make_groups()
    write(HERE/'groups.csv',[dict(model_id=key,group=kind,seeds=' '.join(map(str,seeds))) for key,kind,seeds in groups])
    c = js(BASE/'config.json')
    d = read(BASE/'labels.csv').set_index('obs_id',drop=False)
    p = forecasts(d,groups)
    write(HERE/'predictions.csv',p)
    series = metrics.by_series(p,d,c)
    system = metrics.systems(series)
    summary = metrics.summary(series)
    assert series.full.all() and len(summary)==2*len(groups)
    assert summary.points.eq(len(d)).all() and summary.pairs.eq(641).all()
    group_labels = {key:kind for key,kind,_ in groups}
    for frame,name in [(series,'series'),(system,'systems'),(summary,'metrics')]:
        frame['group'] = frame.model_id.map(group_labels)
        write(HERE/(name+'.csv'),frame)
    src = read(BASE/'summary.csv').set_index(['variant','model_id'])
    control = []
    for a,b in [('original_three',fit.MAIN),('H','H')]:
        for variant in ('strict','blocked'):
            got = summary[(summary.model_id==a)&(summary.variant==variant)].iloc[0]
            want = src.loc[(variant,b)]
            for key in FIELDS:
                delta = float(got[key]-want[key])
                assert abs(delta)<1.e-12
                control.append(dict(variant=variant,model_id=b,metric=key,original=want[key],computed=got[key],delta=delta))
    write(HERE/'reference_check.csv',control)
    table = spread(summary)
    write(HERE/'spread.csv',table)
    write(HERE/'spread_systems.csv',spread(system,True))
    pair,obs,checks = pairs(p,c['tie'])
    merged = checks.merge(series,on=['variant','model_id','series','system'],validate='1:1')
    assert len(merged)==len(checks)
    np.testing.assert_allclose(merged.C_x,merged.C_y,atol=1.e-14,rtol=0.)
    write(HERE/'pairs.csv',pair)
    write(HERE/'observations.csv',obs)
    flips = []
    for (variant,group),r in pair.groupby(['variant','group']):
        n = int(r.n_trials.iloc[0])
        assert len(r)==641
        z = obs[(obs.variant==variant)&(obs.group==group)]
        flips.append(dict(variant=variant,group=group,pairs=len(r),always_right=int(sum(r.right==n)),
                          always_wrong=int(sum(r.wrong==n)),always_tied=int(sum(r.tied==n)),flip=int(sum(r.sign_flip)),
                          mean_sd_mm=z.sd_mm.mean(),median_sd_mm=z.sd_mm.median(),max_sd_mm=z.sd_mm.max()))
    write(HERE/'pair_summary.csv',flips)
    clf = read(HERE/'gfa_predictions.csv',keep_default_na=False)
    clf = clf.loc[clf.obs_id.isin(d.index)]
    assert len(clf)==len(d)*len(SEEDS)
    class_rows = []
    for name,kind,g in groups:
        if kind not in ['single','triple']: continue
        a = np.stack([clf[clf.seed==s].set_index('obs_id').loc[d.index,PROBS].values for s in g]).mean(axis=0)
        labels = fit.LABELS[a.argmax(axis=1)]
        class_rows.append(dict(model_id=name,group=kind,mean_p_BMG=a[:,0].mean(),max_p_BMG=a[:,0].max(),
                               **{k:int((labels==k).sum()) for k in fit.LABELS}))
    write(HERE/'gfa_counts.csv',class_rows)
    elapsed = perf_counter()-start
    details = dict(n_single=len(NEW),n_triple=len(NEW)//3,source_seeds=list(ORIGINAL),refits_control=CONTROL,
                   observations=len(d),rows=len(p),summary_rows=len(summary),pairs_per_variant=641,
                   reference_max_abs=max(abs(t['delta']) for t in control),independent_pair_checks=len(checks),
                   metric_tie=c['tie'],effect_equality=EPS,ddof=1,quantile_method='linear',
                   analysis_seconds=elapsed,overall_seconds=elapsed+doc['training_total_seconds'],
                   code_sha256=sha(__file__),outputs_sha256={f.name:sha(f) for f in sorted(HERE.glob('*.csv'))})
    dump(HERE/'analysis.json',details)
    print(table[['variant','group','metric','mean','sd','minimum','maximum','H','better_H','equal_H','original_three','better_original_three']].to_string(index=False))
    print(pd.DataFrame(flips).to_string(index=False))
    print(f'Cross-check against LIT04 passed. Analysis {elapsed:.3f} s.')


if __name__=='__main__':
    main()
