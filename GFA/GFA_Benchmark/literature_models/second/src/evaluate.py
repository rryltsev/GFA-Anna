from dataio import *
from metrics import by_series,systems,summary,paired,diagnostics,control,eps,metric
from area import areas
from funnel import _evaluate
from math import ceil
from joblib import Parallel,delayed
from complements import ids
import time
RUNS=['m08','m08vec','d20','m10','controls','cnn','z23']
KEYS='H H15 W negP RF M05_RQGPR X20_RF Median Random B_delta_Hmix X21_C X21_R M12_frac M12_random RF_base Z23_stack M10_base M10_mixup HE gamma1 gamma2 gamma3 entropy DU22_Magpie'.split()
def merge_map(s,n,base,root,out):
    fn=f'{s}_{n}.npz'
    with np.load(base/'maps'/fn)as f:
        values={k:f[k]for k in f.files if k in KEYS or k=='fractions'}
    for module in RUNS:
        z=root/module/'maps'/fn
        if not z.exists() and module=='m08vec':continue
        with np.load(z)as f:
            for k in f.files:
                if k=='fractions':np.testing.assert_allclose(values[k],f[k]);continue
                assert f[k].shape==(n*n,) and k not in values,(k,f[k].shape)
                values[k]=f[k]
    np.savez_compressed(out/'maps'/fn,**values)
    # These layers are used by the unchanged R9 location evaluator.
    for k in ['M13_','Z23_']:shutil.copyfile(base/'maps'/(k+fn),out/'maps'/(k+fn))
def assemble(c,base,root,out):
    d=read(base/'labels.csv');b=read(base/'training_blocked.csv')
    flds={k:(u,t)for k,u,t in folds(d,b,c)}
    for name,(u,t) in flds.items():
        f=read(base/'splits'/f'{name}.csv')
        assert set(f[f.role=='train'].obs_id)==set(u.obs_id)and set(f[f.role=='test'].obs_id)==set(t.obs_id)
        assert not any(block(u,t))
    old=read(base/'predictions.csv');old=old[old.model_id.isin(KEYS)]
    history=[];frames=[];log=[]
    for k in RUNS[:-1]:
        f=read(root/k/'seeds.csv');assert f.pred_mm.notna().eq(f.status=='ok').all()
        assert not f.duplicated(['fold','seed','model_id','obs_id']).any()
        assert set(f.fold)==set(flds) and set(f.seed)==set(c['seeds'])
        for (name,key),g in f.groupby(['fold','model_id']):
            u,t=flds[name]
            assert len(g)==len(t)*len(c['seeds'])and set(g.obs_id)==set(t.obs_id)
            pivot=g.pivot(index='obs_id',columns='seed',values='pred_mm').loc[t.obs_id,c['seeds']]
            assert not (pivot.values<0).all()
            v=pivot.values
            pred=10.**np.log10(v).mean(1) if key.startswith('M12_')or key=='CTRL_S4_RF' else v.mean(1)
            z=t[['obs_id','system','series_id','source_group','panel']].rename(columns={'series_id':'series'}).copy()
            z['snapshot']=c['snapshot'];z['fold']=name;z['model_id']=key;z['seed']='mean3'
            var='blocked'if name=='blocked'else 'strict'
            if k=='m08vec':var='diagnostic_blocked'if name=='blocked'else 'diagnostic'
            z['variant']=var;z['seed_sd']=v.std(1)
            z['raw_score']=z['score']=z['pred_mm']=pred;z['p_ge5']=np.nan
            z['status']=np.where(np.isfinite(pred),'ok','missing')
            reasons=g[g.status!='ok'].drop_duplicates('obs_id').set_index('obs_id').reason
            z['reason']=z.obs_id.map(reasons).fillna('')
            z['train_hash']=ids(u);z['n_train']=len(u)
            frames.append(z)
            log.append(dict(model_id=key,fold=name,folder=k,variant=var,training_pool=len(u),pool_hash=ids(u),test=len(t),ok=np.isfinite(pred).sum(),seeds=len(c['seeds'])))
        history.append(f)
    p=pd.concat([old,*frames],ignore_index=True)
    assert not p.duplicated(['variant','model_id','obs_id']).any()
    assert len(p)==len(d)*p.groupby(['variant','model_id']).ngroups
    for k in ['H','H15','W','RF','negP']:
        pd.testing.assert_frame_equal(p[p.model_id==k].reset_index(drop=True),old[old.model_id==k].reset_index(drop=True),check_dtype=False)
    write(out/'predictions.csv',p);write(out/'seeds.csv',pd.concat(history,ignore_index=True));write(out/'training_index.csv',log)
    return d,p
def stack_and_x21(d,p,out):
    z=p[p.model_id.isin(['X21_R','X21_C','X21_mix'])].merge(d[['obs_id','low','formula']])
    z=z.pivot(index=['variant','system','obs_id','formula','low'],columns='model_id',values='score').reset_index()
    z['conditional_error']=abs(z.X21_R-z.low).where(z.low>=5)
    z['high_label']=z.low>=5;z['sq_error']=(z.high_label.astype(int)-z.X21_C)**2
    write(out/'x21_observations.csv',z)
    write(out/'x21_conditional.csv',z.groupby(['variant','system'],as_index=False).agg(n=('obs_id','size'),n_ge5=('high_label','sum'),mae_ge5=('conditional_error','mean'),p_ge5=('X21_C','mean'),mean_sq_probability_error=('sq_error','mean')))
def budget(c,d,p,out,base):
    src=read(base/'funnel.csv');w=p[p.variant=='strict'].pivot(index='obs_id',columns='model_id',values='score')
    rows=[]
    for sid,g in d.groupby('series_id'):
        g=g.sort_values('obs_id');s=g.system.iat[0];x={k:a.values for k,a in w.loc[g.obs_id].items()}
        chosen=src[(src.system==s)&(src.second=='inner_selected')].iloc[0]
        y=g.low.values;n=len(y);cache={}
        for first in sorted(x):
            stages=[('direct',first),('RF','RF'),('inner_selected',chosen.selected_model)]
            if first=='X21_C':stages.append(('X21_R','X21_R'))
            if first in ['Random','H','negP','B_delta_Hmix','W','X21_C']:
                stages+=[(k,k)for k in x if k.startswith(('M10_','D20_','M08_','M12_','Z23_','X21_mix','CTRL_','M05_'))]
            for label,k in stages:
                for q in c['budgets']:
                    h=max(2,ceil(q*n));k0=first,k,h
                    if k0 not in cache:cache[k0]=_evaluate(y,x,first,k,h,c) if k in x else dict(status='unavailable')
                    rows.append(dict(snapshot=c['snapshot'],system=s,series=sid,source_group=g.source_group.iat[0],filter=first,second=label,selected_model=k,q=q,n=n,kept=h,fraction=h/n,n_good=sum(y>=5),n_leaders=sum(y==max(y)),**cache[k0]))
    write(out/'funnel.csv',rows);f=pd.DataFrame(rows).query("status=='ok'")
    key=['filter','second','q'];cols=['fraction','loss_good1','loss_leader1','loss_good2_extra','loss_leader2_extra','hit2','best2_mm','regret2_mm']
    z=f.groupby(key+['system'])[cols].mean().reset_index()
    a=z.groupby(key)[cols].mean();a['systems']=z.groupby(key).system.size()
    write(out/'funnel_summary.csv',a.reset_index())
    same=src[src.status=='ok'].merge(f,on=key+['system','series'],suffixes=('_before',''))
    for field in cols:np.testing.assert_allclose(same[field+'_before'],same[field],atol=1.e-10,equal_nan=True)
    print('Matching funnel checks',len(same),flush=True)
def analyze(base,root,out,maps=True):
    c=js(base/'config.json');out.mkdir(exist_ok=True,parents=True)
    for f in ['labels.csv','training_blocked.csv','id_crosswalk.csv','config.json','centres.json','funnel_inner.csv','row_checks.csv','overlap.csv','literature_overlap.csv','changes.csv']:
        shutil.copyfile(base/f,out/f)
    shutil.copytree(base/'splits',out/'splits',dirs_exist_ok=True)
    d,p=assemble(c,base,root,out)
    a=d.set_index('obs_id',drop=False);t=by_series(p,a,c)
    write(out/'by_series.csv',t);write(out/'by_system.csv',systems(t));summarytable=summary(t)
    write(out/'summary.csv',summarytable);write(out/'coverage.csv',summarytable.iloc[:,:9])
    if not c.get('new_csv'):control(t,out)
    ref=read(base/'summary.csv');ref=ref[ref.model_id.isin(KEYS)]
    pd.testing.assert_frame_equal(ref.reset_index(drop=True),summarytable[summarytable.model_id.isin(KEYS)].reset_index(drop=True),check_dtype=False,rtol=1.e-10,atol=1.e-10)
    diagnostics(p,a,t,c,out);paired(t,c,out);stack_and_x21(d,p,out)
    print('Metrics',len(summarytable),flush=True)
    if maps:
        (out/'maps').mkdir(exist_ok=True)
        Parallel(n_jobs=3)(delayed(merge_map)(s,n,base,root,out)for s in sorted(d.system.unique())for n in c['grids'])
    areas(c,out)
    loc=read(out/'area.csv')
    chk=loc[(loc['mode']=='area')&(loc.threshold==5)&(loc.q==.2)]
    q=chk.pivot(index=['system','series','model_id'],columns='cells',values=['R','U','F'])
    q.columns=[str(k)+'_'+str(n)for k,n in q.columns];write(out/'convergence.csv',q.reset_index())
    m=read(out/'area_missing.csv');print('Missing maps',m.model_id.unique(),flush=True)
    budget(c,d,p,out,base)
    print('Done',flush=True)
if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=P);ap.add_argument('--out',type=P);ap.add_argument('--root',type=P);ap.add_argument('--reuse-maps',action='store_true')
    a=ap.parse_args();analyze(a.base,a.root,a.out,not a.reuse_maps)
