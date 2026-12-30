"""Third release. Common R9 controls, measurements, maps and paired comparisons."""
from dataio import *
from metrics import by_series,systems,summary,control,diagnostics,paired,ci
from area import areas
from funnel import _evaluate
from math import ceil
from joblib import Parallel,delayed
import argparse
FIRST='H H15 RF W negP PHS Median Random B_delta_Hmix HE gamma1 gamma2 gamma3 entropy M05_RQGPR X20_RF'.split()
SECOND='D20_multi M08_CrabNet M10_DPN M10_RF Z23_stack Z23_DNN CTRL_CNN100 CTRL_S4_RF'.split()
NEW='Z22_CNN Z22_all M11_NN M11_XGB'.split()
SEED=[20261228,20261229,20261230]
def make_map(s,n,base,prior,out):
    fn=f'{s}_{n}.npz';fields={}
    for dr,keys in [(base,FIRST),(prior,SECOND)]:
        with np.load(dr/'maps'/fn)as f:
            for k in keys+['fractions']:
                if k not in f.files:raise KeyError(k)
                if k=='fractions' and k in fields:np.testing.assert_array_equal(fields[k],f[k])
                fields[k]=f[k]
    for mod in ['fields','z22','m11']:
        with np.load(out/'methods'/mod/'maps'/fn)as f:
            for k in f.files:
                if k=='fractions':np.testing.assert_allclose(fields[k],f[k]);continue
                if k not in NEW and not k.startswith(('PHS_','PHSS_')):continue
                assert k not in fields and f[k].shape==(n*n,)
                fields[k]=f[k]
    fields['Z22_clip']=np.maximum(0.,fields['Z22_CNN'])
    np.savez_compressed(out/'maps'/fn,**fields)
    for pref in ['M13_','Z23_']:shutil.copyfile(base/'maps'/(pref+fn),out/'maps'/(pref+fn))
def refhash(df):
    return digest('\n'.join(f'{i}|{y:.17g}'for i,y in zip(df.obs_id,df.low)))
def tab(c,name,t,k,variant,pred,sd,n,h,seeds,unseen='no_input'):
    z=t[['obs_id','system','series_id','source_group','panel']].rename(columns={'series_id':'series'}).copy()
    z['snapshot']=c['snapshot'];z['fold']=name;z['model_id']=k;z['seed']=seeds;z['variant']=variant
    z['seed_sd']=sd;z['raw_score']=z['score']=z['pred_mm']=pred;z['p_ge5']=np.nan
    z['status']=np.where(np.isfinite(pred),'ok','missing')
    z['reason']=np.where(np.isfinite(pred),'',unseen);z['train_hash']=h;z['n_train']=n
    return z
def aggregate(c,base,prior,out,d,b):
    p1=read(base/'predictions.csv');p2=read(prior/'predictions.csv')
    frames=[p1[p1.model_id.isin(FIRST)],p2[p2.model_id.isin(SECOND)],read(out/'methods/fields/predictions.csv')]
    seed=pd.concat([read(out/'methods'/k/'seeds.csv') for k in ['z22','m11']],ignore_index=True)
    assert set(seed.model_id)==set(NEW) and not seed.duplicated(['fold','obs_id','model_id','seed']).any()
    assert len(seed)==len(NEW)*2*len(d)*len(SEED)
    write(out/'seeds.csv',seed);diag=[];index=[]
    for name,u,t in folds(d,b,c):
        spl=read(base/'splits'/f'{name}.csv')
        assert set(u.obs_id)==set(spl[spl.role=='train'].obs_id) and set(t.obs_id)==set(spl[spl.role=='test'].obs_id)
        assert not any(block(u,t))
        var='blocked'if name=='blocked'else 'strict'
        for k in NEW:
            part=seed[(seed.model_id==k)&(seed.fold==name)]
            assert set(t.obs_id)==set(part.obs_id)and set(part.seed)==set(SEED)
            a=part.pivot(index='obs_id',columns='seed',values='pred_mm').loc[t.obs_id,SEED].to_numpy()
            pred=a.mean(1);sd=a.std(1)
            train=u[u.low>=1] if k=='Z22_CNN' else u
            h=refhash(train)
            if k.startswith('Z22'):
                zz=read(out/'methods/z22/fits.csv');zz=zz[(zz.model_id==k)&(zz.fold==name)]
                assert len(zz)==3 and all(set(b.split())==set(train.obs_id)for b in zz.train_ids)
            index.append(dict(model_id=k,fold=name,variant=var,n_train=len(train),n_test=len(t),train_hash=h,train_ids=' '.join(train.obs_id),test_ids=' '.join(t.obs_id)))
            frames.append(tab(c,name,t,k,var,pred,sd,len(train),h,'mean3'))
            if k=='Z22_CNN':
                frames.append(tab(c,name,t,'Z22_clip',var,np.maximum(0,pred),sd,len(train),h,'mean3_then_clip'))
            for i,v,j in zip(t.obs_id,pred,sd):
                diag.append(dict(fold=name,variant=var,model_id=k,obs_id=i,pred_mm=v,negative=v<0,seed_sd=j))
    write(out/'training_index.csv',index);write(out/'seed_spread.csv',diag)
    p=read(out/'methods/m11/author_predictions.csv')
    for version,g in p.groupby('variant'):
        assert set(g.obs_id)==set(d.obs_id)and set(g.seed)==set(range(1,8))
        v=g.pivot(index='obs_id',columns='seed',values='pred_mm').loc[d.obs_id].values
        assert np.logical_or(np.isfinite(v).all(1),np.isnan(v).all(1)).all()
        frames.append(tab(c,'published',d,'M11_archive_'+version,'diagnostic',v.mean(1),v.std(1),792 if version=='full'else 942,
              sha(L/'third/m11/GMR-Net.zip'),'mean7',g.drop_duplicates('obs_id').set_index('obs_id').loc[d.obs_id].reason.fillna('unsupported').to_numpy()))
    df=pd.concat(frames,ignore_index=True)
    assert not df.duplicated(['variant','model_id','obs_id']).any()
    assert len(df)==len(d)*df.groupby(['variant','model_id']).ngroups
    write(out/'predictions.csv',df)
    return df
def extra_contrasts(t,out):
    pairs=[('M11_XGB','M11_NN'),('M11_XGB','M10_DPN'),('Z22_CNN','CTRL_CNN100'),('Z22_clip','Z22_CNN'),
           ('PHS_Gallego','PHS'),('PHSS_Gallego','negP'),('PHS_Gallego_gate','PHS_Gallego'),('PHS_Bhatt_gate','PHS')]
    rows=[]
    for variant,df in t[t.full].groupby('variant'):
        for r,k in pairs:
            z=df[df.model_id==r].merge(df[df.model_id==k],on=['series','system','source_group'],suffixes=('_r','_k'))
            for field in ['C','hit2','mae','regret2']:
                effect=(z[field+'_r']-z[field+'_k'])*(-1 if field in ['mae','regret2']else 1)
                for u in ['system','source_group']:
                    v=effect.groupby(z[u]).mean().dropna().values
                    if not len(v):continue
                    lo,hi=ci(v);rows.append(dict(variant=variant,reference=r,other=k,metric=field,unit=u,n=len(v),effect=v.mean(),lo=lo,hi=hi))
    write(out/'contrasts.csv',rows)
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
                stages+=[(k,k)for k in ['Z22_CNN','M11_NN','M11_XGB','M10_RF','Z23_DNN']]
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
def run(base,prior,out,reuse=False):
    c=js(base/'config.json');assert c==js(prior/'config.json')
    assert sha(base/'labels.csv')==sha(prior/'labels.csv')
    out.mkdir(parents=True,exist_ok=True)
    for f in ['labels.csv','training_blocked.csv','id_crosswalk.csv','config.json','centres.json','funnel_inner.csv','row_checks.csv','changes.csv']:
        shutil.copyfile(base/f,out/f)
    shutil.copytree(base/'splits',out/'splits',dirs_exist_ok=True)
    d=read(base/'labels.csv');b=read(base/'training_blocked.csv');lab=d.set_index('obs_id',drop=False)
    p=aggregate(c,base,prior,out,d,b);t=by_series(p,lab,c)
    write(out/'by_series.csv',t);write(out/'by_system.csv',systems(t));u=summary(t);write(out/'summary.csv',u);write(out/'coverage.csv',u.iloc[:,:9])
    if not c.get('new_csv'):control(t,out)
    for dr,ks in [(base,FIRST),(prior,SECOND)]:
        a=read(dr/'summary.csv')
        pd.testing.assert_frame_equal(a[a.model_id.isin(ks)].reset_index(drop=True),u[u.model_id.isin(ks)].reset_index(drop=True),check_dtype=False,rtol=1e-10,atol=1e-10)
    diagnostics(p,lab,t,c,out);paired(t,c,out);extra_contrasts(t,out)
    print('Metrics',len(u),flush=True)
    (out/'maps').mkdir(exist_ok=True)
    if not reuse:Parallel(n_jobs=3)(delayed(make_map)(s,n,base,prior,out)for s in sorted(d.system.unique())for n in c['grids'])
    areas(c,out)
    loc=read(out/'area.csv')
    main=loc[(loc['mode']=='area')&(loc.threshold==5)&(loc.q==.2)]
    q=main.pivot(index=['system','series','model_id'],columns='cells',values=['R','U','F'])
    q.columns=[str(k)+'_'+str(n)for k,n in q.columns];write(out/'convergence.csv',q.reset_index())
    budget(c,d,p,out,base)
    print('Finished',flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for k in ['base','prior','out']:ap.add_argument('--'+k,type=P,required=True)
    ap.add_argument('--reuse',action='store_true')
    run(**vars(ap.parse_args()))
