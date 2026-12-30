"""M11 benchmark adaptation. No external labels, learned weights or global PMI."""
import os
os.environ['CUBLAS_WORKSPACE_CONFIG']=':4096:8'
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import argparse,hashlib,time
import numpy as np
import pandas as pd
import sklearn
import xgboost as xgb
from torch_env import torch
from net import GraphModel,tensors,F
from hagc import Prior,batch

SEEDS=(20261228,20261229,20261230)
IDS=('M11_NN','M11_XGB')
torch.set_num_threads(1)
torch.use_deterministic_algorithms(True)
torch.backends.cuda.matmul.allow_tf32=False
torch.backends.cudnn.allow_tf32=False


def digest(ids):
    return hashlib.sha256('\n'.join(ids).encode()).hexdigest()


def components(train):
    """Merge overlapping source, system or duplicate groups before any split."""
    groups=[]
    keys=[]
    for row in train.itertuples():
        key={('source',row.source_group),('key',row.key),('system',row.system)}
        ids=[row.Index]
        for i in range(len(groups)-1,-1,-1):
            if keys[i]&key:
                key.update(keys.pop(i))
                ids+=groups.pop(i)
        groups.append(ids)
        keys.append(key)
    return sorted([sorted(g) for g in groups],key=lambda g:(-len(g),g[0]))


def separate(a,b):
    assert len(a)>0 and len(b)>0
    assert not set(a.index)&set(b.index)
    for k in ['source_group','series_id','system','key']:
        assert not set(a[k])&set(b[k]),k
    a_el=[set(s.split('-')) for s in a.system.unique()]
    b_el=[set(s.split('-')) for s in b.system.unique()]
    assert not any(i<=j or j<=i for i in a_el for j in b_el)


def inner_splits(train):
    groups=components(train)
    if len(groups)<3:
        raise ValueError('Need three disjoint source/system components for M11 OOF')
    parts=[[] for _ in range(3)]
    for ids in groups:
        min(parts,key=len).extend(ids)
    for part in parts:
        training=train.drop(index=part)
        validation=train.loc[sorted(part)]
        separate(training,validation)
        yield training,validation


def graphs(prior,data):
    systems=[tuple(s.split('-')) for s in data.system]
    return batch(prior,systems,data[['x1','x2','x3']].to_numpy(float))


def network(train,seed):
    """Group validation for selecting the NN epoch, nested inside the fit."""
    groups=components(train)
    hold=min(groups,key=lambda g:(abs(len(g)-.15*len(train)),g[0]))
    fit=train.drop(index=hold)
    val=train.loc[hold]
    separate(fit,val)
    prior=Prior([tuple(s.split('-')) for s in fit.system])
    tr=tensors(graphs(prior,fit)[:4])
    va=tensors(graphs(prior,val)[:4])
    y=torch.tensor(fit.low.to_numpy(),dtype=torch.float32)
    truth=torch.tensor(val.low.to_numpy(),dtype=torch.float32)
    torch.manual_seed(seed)
    net=GraphModel()
    opt=torch.optim.AdamW(net.parameters(),lr=.0008,weight_decay=5e-5,foreach=True)
    sched=torch.optim.lr_scheduler.ReduceLROnPlateau(opt,patience=30,factor=.5)
    best=np.inf
    for epoch in range(1,251):
        net.train()
        for idx in torch.randperm(len(fit)).split(32):
            opt.zero_grad(set_to_none=True)
            pred,_=net(*(a[idx] for a in tr))
            loss=F.huber_loss(pred,y[idx],delta=1.5)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(),1.,error_if_nonfinite=True)
            opt.step()
        net.eval()
        with torch.no_grad():
            mse=float(F.mse_loss(net(*va)[0],truth))
        if mse<best:
            best=mse
            best_epoch=epoch
            weights={k:w.detach().clone() for k,w in net.state_dict().items()}
        sched.step(mse)
    net.load_state_dict(weights)
    return prior,net.eval(),dict(gradient_ids='|'.join(fit.index),validation_ids='|'.join(val.index),
                                best_mse=best,best_epoch=best_epoch,tau=prior.tau,
                                prior_elements='|'.join(prior.symbols),n_fit=len(fit),n_val=len(val))


@torch.inference_mode()
def encode(model,features,device='cpu'):
    d,g=model(*tensors(features[:4],device))
    return d.cpu().numpy(),np.column_stack((g.cpu().numpy(),features[3],features[4]))


def corrector(x,r,seed):
    assert x.shape==(len(r),74) and np.isfinite(x).all() and np.isfinite(r).all()
    params=dict(eta=.05,max_depth=3,min_child_weight=16,subsample=.9,colsample_bytree=.75,
                gamma=.5,alpha=1,reg_lambda=6,objective='reg:squarederror',eval_metric='rmse',
                tree_method='hist',device='cpu',seed=seed,nthread=1)
    d=xgb.DMatrix(x,label=r,nthread=1)
    return xgb.train(params,d,num_boost_round=6000,evals=[(d,'train')],early_stopping_rounds=300,
                     verbose_eval=False)


def estimate(model,correction,features,device='cpu'):
    raw,x=encode(model,features,device)
    if device=='cpu':
        r=correction.inplace_predict(x,iteration_range=(0,correction.best_iteration+1))
    else:
        r=correction.predict(xgb.DMatrix(x,nthread=1),iteration_range=(0,correction.best_iteration+1))
    return np.stack([np.logaddexp(0.,raw),np.logaddexp(0.,raw+r)],axis=1),raw,r


def saved_network(a,seed,folder,reuse):
    # Cache only locally produced numeric buffers, keyed by the actual training data.
    import json
    code=Path(__file__).resolve().parent
    h=hashlib.sha256(a.to_csv().encode())
    for name in ('train.py','net.py','hagc.py','periodic_table.json.gz'):
        h.update((code/name).read_bytes())
    path=folder/f'{h.hexdigest()}_{seed}.npz'
    if not (reuse and path.exists()):
        _,net,diag=network(a,seed)
        np.savez_compressed(path,meta=json.dumps(diag),**{k:v.detach().numpy() for k,v in net.state_dict().items()})
    return path


def from_saved(path,a):
    import json
    model=GraphModel()
    with np.load(path,allow_pickle=False) as f:
        model.load_state_dict({k:torch.as_tensor(f[k]) for k in model.state_dict()})
        diag=json.loads(str(f['meta']))
    fit=a.loc[diag['gradient_ids'].split('|')]
    prior=Prior([tuple(s.split('-')) for s in fit.system])
    assert abs(diag['tau']-prior.tau)<1e-6
    return prior,model.eval(),diag


def main(base,out,maps,map_device,workers,reuse):
    out.mkdir(parents=True,exist_ok=True)
    if maps:
        (out/'maps').mkdir(exist_ok=True)
    if map_device=='auto':
        map_device='cuda' if torch.cuda.is_available() else 'cpu'
    data=pd.concat([pd.read_csv(base/name) for name in ('labels.csv','training_blocked.csv')])
    data=data.set_index('obs_id',verify_integrity=True)
    splits=sorted((base/'splits').glob('*.csv'))
    runs={}
    for path in splits:
        if path.stem=='extended_ids':
            continue
        df=pd.read_csv(path)
        assert df.obs_id.is_unique and df.role.isin(['train','test','excluded']).all()
        train=data.loc[sorted(df.loc[df.role=='train','obs_id'])]
        test=data.loc[df.loc[df.role=='test','obs_id']]
        separate(train,test)
        assert train.low.eq(train.high).all()
        runs[path.stem]=(train,test)
    cache={}
    from concurrent.futures import ProcessPoolExecutor
    directory=out/'trained'
    directory.mkdir(exist_ok=True)
    pool=ProcessPoolExecutor(max_workers=workers)
    pending={}
    for a,b in runs.values():
        for part in [a]+[tr for tr,te in inner_splits(a)]:
            for seed in SEEDS:
                key=digest(part.index),seed
                if key not in pending:
                    pending[key]=pool.submit(saved_network,part,seed,directory,reuse)
    print(f'Planned {len(pending)} distinct NN fits',flush=True)
    boosters={}
    details=[]
    records=[]
    oof=[]
    for fold,(train,test) in runs.items():
        start=time.perf_counter()
        for seed in SEEDS:
            x_oof=[]
            y_oof=[]
            ids=[]
            def learn(a,b,kind):
                key=(digest(a.index),seed)
                cached=key in cache
                if not cached:
                    cache[key]=from_saved(pending[key].result(),a)
                prior,net,diag=cache[key]
                unknown=sorted(set('-'.join(b.system).split('-'))-set(prior.symbols))
                details.append(dict(fold=fold,seed=seed,stage=kind,cache_hit=cached,
                                    train_hash=key[0],eval_ids='|'.join(b.index),n_eval=len(b),
                                    unknown_elements='|'.join(unknown),**diag))
                return prior,net,graphs(prior,b)
            for part,(a,b) in enumerate(inner_splits(train)):
                prior,net,f=learn(a,b,'inner_'+str(part))
                pred,x=encode(net,f)
                residual=b.low.to_numpy()-pred
                x_oof.extend(x)
                y_oof.extend(residual)
                ids.extend(b.index)
                for obs_id,d,r in zip(b.index,pred,residual):
                    oof.append(dict(fold=fold,seed=seed,part=part,obs_id=obs_id,
                                    pred_raw_mm=d,residual_mm=r,train_hash=digest(a.index)))
            assert sorted(ids)==list(train.index)
            prior,net,f=learn(train,test,'outer')
            key=(digest(train.index),seed)
            if key not in boosters:
                boosters[key]=corrector(np.stack(x_oof),np.asarray(y_oof),seed)
            boost=boosters[key]
            details[-1]['xgb_trees']=boost.best_iteration+1
            pred,raw,r=estimate(net,boost,f)
            assert np.isfinite(pred).all()
            for idx,obs_id in enumerate(test.index):
                for j,model in enumerate(IDS):
                    records.append(dict(fold=fold,obs_id=obs_id,model_id=model,seed=seed,
                                        pred_mm=pred[idx,j],status='ok',reason=''))
            print(f'{fold} {seed} nets={len(cache)} trees={boost.best_iteration+1} {time.perf_counter()-start:.1f}s',flush=True)
        pd.DataFrame(records).to_csv(out/'seeds.csv',index=False)
        pd.DataFrame(details).to_csv(out/'fits.csv',index=False)
        pd.DataFrame(oof).to_csv(out/'oof.csv',index=False)
    pool.shutdown()
    if not maps:
        return
    for fold,(train,test) in runs.items():
        if fold=='blocked':
            continue
        assert set(test.system)=={fold}
        t=time.perf_counter()
        ensemble=[]
        for seed in SEEDS:
            key=(digest(train.index),seed)
            prior,net,_=cache[key]
            boost=boosters[key]
            boost.set_param({'device':map_device})
            ensemble.append((net.to(map_device),boost))
        for n in [100,200,400]:
            name=f'{fold}_{n}.npz'
            with np.load(base/'maps'/name,allow_pickle=False) as source:
                fractions=source['fractions']
            y=np.empty((len(fractions),2),float)
            for first in range(0,len(fractions),16384):
                sl=slice(first,first+16384)
                features=prior.transform(tuple(fold.split('-')),fractions[sl])
                pred=[estimate(net,boost,features,map_device)[0] for net,boost in ensemble]
                y[sl]=np.mean(pred,axis=0,dtype=float)
            assert np.isfinite(y).all()
            np.savez_compressed(out/'maps'/name,**dict(zip(IDS,y.T)))
        print(f'{fold} maps={map_device} {time.perf_counter()-t:.1f}s',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--maps',action='store_true')
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--reuse',action='store_true')
    parser.add_argument('--map-device',choices=['auto','cpu','cuda'],default='auto')
    main(**vars(parser.parse_args()))
