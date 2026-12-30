"""Expand the immutable LIT03 panel with new D05 models."""
from fit import *
from metrics import by_series,systems,summary,control,diagnostics,paired,ci,binomtest
from area import areas
from funnel import _evaluate
from math import ceil
# Same paired system/source bootstrap as literature_models/src/metrics.py, Ward as reference.
def ward_pairs(t,c,out):
    res=[];detail=[];leave=[]
    for (var,k),g in t[t.full].groupby(['variant','model_id']):
        for ref in [MAIN]:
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
    for (var,f,unit),g in df[df.reference==MAIN].groupby(['variant','metric','unit']):
        x=g[g.n.eq(g.n.max())].sort_values('p_sign')
        if len(x):df.loc[x.index,'p_holm']=np.minimum(1,np.maximum.accumulate(x.p_sign.values*np.arange(len(x),0,-1)))
    write(out/'ward_paired.csv',df);write(out/'ward_effects.csv',detail);write(out/'ward_leave_one_out.csv',leave)
# Extend the pre-existing LIT03 two-stage comparisons without refitting any earlier selector.
def budget(c,d,p,out,base):
    src=read(base/'funnel.csv');w=p[p.variant=='strict'].pivot(index='obs_id',columns='model_id',values='score')
    xtra=read(base/'predictions.csv').query("variant=='strict' and model_id=='DU22_Magpie'").set_index('obs_id')
    w['DU22_Magpie']=xtra.score
    rows=[]
    for sid,g in d.groupby('series_id'):
        g=g.sort_values('obs_id');s=g.system.iat[0];x={k:a.values for k,a in w.loc[g.obs_id].items()}
        chosen=src[(src.system==s)&(src.second=='inner_selected')].iloc[0]
        y=g.low.values;n=len(y);cache={}
        for first in sorted(set(x)-{'DU22_Magpie'}):
            stages=[('direct',first),('RF','RF'),('inner_selected',chosen.selected_model)]
            if first in ['Random','H','negP','PHS','PHS_Gallego','PHSS_Gallego','W','B_delta_Hmix']:
                stages+=[(k,k)for k in ['Z22_CNN','M11_NN','M11_XGB','M10_RF','Z23_DNN',MAIN,PLAIN]]
            if first==GFA:stages.append((MAIN,MAIN))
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
    print('Same funnel values',len(same),flush=True)

def combine(base,prior,out):
    c=js(base/'config.json');assert c==js(prior/'config.json')
    d=read(base/'labels.csv')
    for f in ['labels.csv','training_blocked.csv','id_crosswalk.csv','config.json','centres.json','funnel_inner.csv','row_checks.csv','changes.csv']:
        shutil.copyfile(base/f,out/f)
    shutil.copytree(base/'splits',out/'splits',dirs_exist_ok=True)
    shutil.copyfile(W/'audit/metrics.csv',out/'historical.csv')
    old=read(prior/'predictions.csv')
    raw=read(out/'ward_seeds.csv')
    frames=[old];spread=[]
    for (k,v),g in raw.groupby(['model_id','variant']):
        cols=[1]if k==FIXED else SEEDS[:3]
        z=g.pivot(index='obs_id',columns='seed',values='score').loc[d.obs_id,cols].values
        a=g[g.seed==cols[0]].set_index('obs_id',drop=False).loc[d.obs_id].copy()
        a['score']=a['raw_score']=z.mean(1)
        a['seed_sd']=z.std(1);a['seed']='fixed_1'if k==FIXED else 'mean3'
        a['pred_mm']=a.score if k!=GFA else np.nan
        a['p_ge5']=np.nan;a['reason']='';a['status']='ok'
        frames.append(a[old.columns]);spread.append(dict(variant=v,model_id=k,negative=int((a.score<0).sum()),
          min_score=a.score.min(),max_score=a.score.max(),mean_seed_sd=a.seed_sd.mean(),max_seed_sd=a.seed_sd.max()))
    p=pd.concat(frames,ignore_index=True)
    assert not p.duplicated(['obs_id','variant','model_id']).any()
    assert len(p)==len(old)+len(d)*8
    write(out/'predictions.csv',p);write(out/'seed_spread.csv',spread)
    lab=d.set_index('obs_id',drop=False)
    t=by_series(p,lab,c);s=summary(t)
    write(out/'by_series.csv',t);write(out/'by_system.csv',systems(t));write(out/'summary.csv',s);write(out/'coverage.csv',s.iloc[:,:9])
    pd.testing.assert_frame_equal(s[~s.model_id.isin(MODEL)].reset_index(drop=True),read(prior/'summary.csv'),rtol=1e-12,atol=1e-12,check_dtype=False)
    if not c.get('new_csv'):control(t,out)
    diagnostics(p,lab,t,c,out);paired(t,c,out);ward_pairs(t,c,out)
    orig=read(prior/'model_registry.tsv',sep='\t').fillna('')
    mask=orig.model_id=='D05'
    for k,v in dict(implementation='adapted',confirmation='partial',independence='clear',points=len(d),predictors=' '.join(MODEL),
                    evidence='README.md',result='WEKA 3.7.13. Внешняя классификация, регрессия на общих разбиениях. Строгий перенос.',missing='Для идентичности исторической статьи нужны исходные разбиения и точные версии её запусков.').items():
        orig.loc[mask,k]=v
    write(out/'model_registry.tsv',orig,'\t')
    cl=read(out/'classifier.csv',keep_default_na=False)
    write(out/'class_by_system.csv',cl.assign(correct=cl.gfa.eq('BMG')).groupby('system').agg(n=('obs_id','size'),correct=('correct','sum'),p_BMG=('p_BMG','mean'),p_None=('p_None','mean'),max_p_BMG=('p_BMG','max')).reset_index())
    oc=read(W/'audit/overlap.csv',keep_default_na=False) if c['snapshot']=='R9' else None
    cross=read(out/'id_crosswalk.csv')
    selected=set(cross[cross.packing==1].system)
    in_pool=read(out/'pool/overlap.csv',keep_default_na=False)
    tests=[('all',set(d.system)),('nonpacking',set(d.system)-selected)]
    if oc is not None:tests+=[('no_ward_raw_exact',set(d.system)-set(oc[oc.relation=='exact'].system)),
        ('no_ward_raw_or_superset',set(d.system)-set(oc.system))]
    tests+=[('unique_leader',set(t[(t.model_id=='H')&(t.variant=='strict')&(t.leaders==1)].system))]
    chunks=[]
    for name,sy in tests:
        if not sy:continue
        a=t[t.system.isin(sy)]
        if name=='unique_leader':a=a[a.leaders==1]
        chunks.append(summary(a).assign(subset=name))
    write(out/'sensitivity.csv',pd.concat(chunks))
    print(s[s.model_id.isin(MODEL+['H','RF','M10_RF'])][['variant','model_id','C','hit2','mae','regret2']].to_string(index=False),flush=True)
    budget(c,d,p,out,base)
def geography(base,prior,out):
    c=js(base/'config.json');areas(c,out)
    a=read(out/'area.csv')
    old=a[~a.model_id.isin(MODEL)]
    pd.testing.assert_frame_equal(old.reset_index(drop=True),read(prior/'area.csv'),rtol=1e-10,atol=1e-10,check_dtype=False)
    v=a[(a['mode']=='area')&(a.q==.2)&(a.threshold==5)]
    q=v.pivot(index=['system','series','model_id'],columns='cells',values=['R','U','F'])
    q.columns=[str(k)+'_'+str(n)for k,n in q.columns];write(out/'convergence.csv',q.reset_index())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for k in ['base','prior','out']:ap.add_argument('--'+k,type=P,required=True)
    ap.add_argument('--phase',choices=['all','score','areas'],default='all')
    args=vars(ap.parse_args());phase=args.pop('phase')
    if phase!='areas':combine(**args)
    if phase!='score':geography(**args)
