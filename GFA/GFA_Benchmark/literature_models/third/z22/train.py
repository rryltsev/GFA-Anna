"""Retrain the CNN from Zhang et al. on an immutable benchmark release."""
import argparse
import hashlib
import json
import time
from pathlib import Path
from zhang import (np,pd,torch,prepare,check_example,fit,infer,design,encode,
                   ELEMENTS,SEEDS,BATCH,EPOCHS)

ROOT=Path(__file__).resolve().parent
ARTICLE=ROOT.parent/'papers'/'1-s2.0-S0022309322004422-main.pdf'
DIGEST='f0894955fd1601bd37eebb42a25d173577cfb53941f5463fad1d4266b80ffe9d'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return pd.read_csv(path,encoding='utf-8-sig',dtype={'obs_id':str},float_precision='round_trip').set_index('obs_id',verify_integrity=True)


def write(path,rows):
    pd.DataFrame(rows).to_csv(path,index=False,encoding='utf-8-sig',lineterminator='\n',float_format='%.17g')


def splits(base):
    labels=read(base/'labels.csv')
    blocked=read(base/'training_blocked.csv')
    pool=pd.concat([labels,blocked],verify_integrity=True)
    for name in sorted(labels.system.unique())+['blocked']:
        f=read(base/'splits'/(name+'.csv'))
        train=pool.loc[f.index[f.role.eq('train')]]
        test=labels.loc[f.index[f.role.eq('test')],['system','source_group','key','x1','x2','x3']]
        assert set(test.index)==set(labels.index if name=='blocked' else labels.index[labels.system.eq(name)])
        assert set(train.index)<=set(blocked.index if name=='blocked' else labels.index)
        assert set(train.index).isdisjoint(test.index)
        assert set(train.source_group).isdisjoint(test.source_group)
        assert set(train.key).isdisjoint(test.key)
        assert not any(set(t.split('-'))<=set(u.split('-')) for t in test.system.unique() for u in train.system.unique())
        assert np.isfinite(train.low).all() and (train.low>0).all()
        assert train.low.eq(train.high).all(), 'Exact training diameters required'
        yield name,train,test


def supported(s):
    return set(s.split('-'))<=set(ELEMENTS)


def clean(u,model_id):
    # Duplicated identical fractions with conflicting labels are excluded entirely.
    reasons=pd.Series('',index=u.index)
    reasons.loc[u.duplicated('key')]='duplicate'
    reasons.loc[u.groupby('key').low.transform('nunique').gt(1)]='conflicting_diameter'
    reasons.loc[~u.system.map(supported)]='outside_H_Fm'
    if model_id=='Z22_CNN':
        reasons.loc[reasons.eq('') & u.low.lt(1)]='below_1_mm'
    return u[reasons.eq('')],reasons[reasons.ne('')]


def optimize(u,seed,device,out,cache):
    x=design(u)
    y=u.low.to_numpy(float)
    fingerprint=sha(('\n'.join(u.index)).encode()+x.tobytes()+y.tobytes())
    key=fingerprint+'_'+str(seed)
    if key not in cache:
        begin=time.perf_counter()
        model,curve=fit(x,y,seed,device)
        mae=np.abs(infer(model,x,device)-y).mean()
        path=out/'weights'/(key+'.npz')
        np.savez(path,**{k:v.detach().cpu().numpy() for k,v in model.state_dict().items()})
        elapsed=time.perf_counter()-begin
        record=dict(fit_key=key,seed=seed,n_train=len(u),train_ids=' '.join(u.index),
                    train_hash=sha('\n'.join(u.index).encode()),train_mae=mae,epochs=EPOCHS,
                    batch=BATCH,seconds=elapsed,weights_hash=sha(path.read_bytes()),
                    curve=json.dumps(curve,separators=(',',':')))
        print(f'fit {len(cache)+1} n={len(u)} seed={seed} MAE={mae:.5f} {elapsed:.2f}s',flush=True)
        cache[key]=(model,record)
    return cache[key]


def run(args):
    prepare()
    base,out=args.base,args.out
    device=args.device or ('cuda' if torch.cuda.is_available() else 'cpu')
    assert base.resolve()!=out.resolve()
    (out/'weights').mkdir(parents=True,exist_ok=True)
    if args.maps:
        (out/'maps').mkdir(exist_ok=True)
    check=check_example()
    if ARTICLE.exists():
        assert sha(ARTICLE.read_bytes())==DIGEST
    check.update(article_sha256=DIGEST,device=device,torch=torch.__version__,batch=BATCH,epochs=EPOCHS,
                 accelerator=torch.cuda.get_device_name() if device=='cuda' else 'CPU',
                 cuda=torch.version.cuda,cudnn=torch.backends.cudnn.version(),seeds=SEEDS)
    inputs=[ROOT/'zhang.py',ROOT/'train.py',base/'labels.csv',base/'training_blocked.csv']
    check['files']={str(p):sha(p.read_bytes()) for p in inputs}
    folds=list(splits(base))
    variants=['Z22_CNN']
    if any((u.low<1).any() for _,u,_ in folds):
        variants.append('Z22_all')
    cache={}
    logs=[]
    rows=[]
    exclusions=[]
    maps=[]
    for fold,u,t in folds:
        p=base/'splits'/(fold+'.csv')
        check['files'][str(p)]=sha(p.read_bytes())
        print('fold',fold,flush=True)
        states={}
        for k in variants:
            keep,reason=clean(u,k)
            if len(keep)<2:
                raise ValueError(f'Not enough training cases in {fold}/{k}')
            exclusions.extend(dict(model_id=k,fold=fold,obs_id=idx,reason=why) for idx,why in reason.items())
            states[k]=[]
            for seed in SEEDS:
                model,record=optimize(keep,seed,device,out,cache)
                states[k].append(model)
                logs.append(dict(model_id=k,fold=fold,n_before=len(u),excluded=len(reason),n_test=len(t),**record))
        for system,g in t.groupby('system'):
            valid=supported(system)
            if valid:
                test=design(g)
            for k,models in states.items():
                for seed,model in zip(SEEDS,models):
                    z=infer(model,test,device) if valid else np.full(len(g),np.nan)
                    rows.extend(dict(fold=fold,obs_id=i,model_id=k,seed=seed,pred_mm=v,
                                status='ok' if valid else 'missing',reason='' if valid else 'outside_H_Fm')
                                for i,v in zip(g.index,z))
            if fold=='blocked' or not args.maps:
                continue
            for n in (100,200,400):
                name=f'{system}_{n}.npz'
                with np.load(base/'maps'/name,allow_pickle=False) as archive:
                    a=archive['fractions']
                assert a.shape==(n*n,3)
                z={}
                outputs={}
                if valid:
                    grid=encode(system.split('-'),a)
                for k,models in states.items():
                    combo=tuple(map(id,models))
                    if combo not in outputs:
                        outputs[combo]=(np.mean([infer(m,grid,device) for m in models],axis=0)
                            if valid else np.full(len(a),np.nan))
                    z[k]=outputs[combo]
                    maps.append(dict(system=system,cells=len(a),model_id=k,fractions_sha256=sha(a.tobytes()),
                                     scores_sha256=sha(z[k].tobytes()),valid=np.isfinite(z[k]).sum(),
                                     min_mm=z[k].min(),max_mm=z[k].max()))
                np.savez_compressed(out/'maps'/name,**z)
    write(out/'seeds.csv',rows)
    write(out/'fits.csv',logs)
    write(out/'excluded.csv',pd.DataFrame(exclusions,columns=['model_id','fold','obs_id','reason']))
    if maps:
        write(out/'maps.csv',maps)
    check.update(distinct_fits=len(cache),variants=variants,seed_rows=len(rows),map_files=len(maps)//len(variants))
    assert len(rows)==2*len(read(base/'labels.csv'))*len(SEEDS)*len(variants)
    (out/'manifest.json').write_text(json.dumps(check,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('PASS',check['distinct_fits'],'independent fits',len(rows),'predictions',check['map_files'],'map files')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--maps',action='store_true')
    p.add_argument('--device',choices=['cpu','cuda'])
    run(p.parse_args())
