"""M11 direct archive replay. Static JSON tree traversal, numeric tensor buffers only."""
from pathlib import Path
import hashlib,io,json,zipfile
from net import GraphModel,torch
from hagc import Prior,TABLE
from train import encode
import pandas as pd
import numpy as np
import argparse

SOURCE=Path(__file__).resolve().parent/'GMR-Net.zip'
DIGEST='d03412dc1bb66e7f9484ad06ff8435cd1022a1699c3da35cbd0bf53a9b218c33'
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==DIGEST
REPO=zipfile.ZipFile(SOURCE)
ROOT='GMR-Net-f2714bea876eae687f19a26cf46ad64e8b47ba42/'
VERSIONS={'full':('ours(fullmodel)',''),'mixup':('ours_mixup','mixup_'),'cutmix':('ours_cutmix','cutmix_')}


def get(path):
    return REPO.read(ROOT+path)


def csv(path):
    return pd.read_csv(io.BytesIO(get(path)))


def read_model(path):
    # Tensor storage IDs follow state_dict order, as checked statically on this archive.
    # pickle is neither loaded nor needed. All dimensions and types are given by our model.
    z=zipfile.ZipFile(io.BytesIO(get(path+'best_model.pth')))
    assert z.read('best_model/byteorder')==b'little'
    model=GraphModel()
    state={}
    for i,(k,t) in enumerate(model.state_dict().items()):
        raw=z.read('best_model/data/'+str(i))
        a=np.frombuffer(raw,dtype='<i8' if t.dtype==torch.int64 else '<f4')
        assert np.all(np.isfinite(a))
        state[k]=torch.as_tensor(a.copy().reshape(t.shape))
    model.load_state_dict(state)
    return model.eval()


def predict_residual(x,path):
    learner=json.loads(get(path))['learner']
    assert learner['learner_model_param']['num_feature']=='74'
    assert learner['objective']['name']=='reg:squarederror' and np.isfinite(x).all()
    trees=learner['gradient_booster']['model']['trees']
    best=int(learner['attributes']['best_iteration'])
    y=np.full(len(x),float(learner['learner_model_param']['base_score']),dtype='f')
    rows=np.arange(len(x))
    for k,tree in enumerate(trees):
        l=np.asarray(tree['left_children'])
        r=np.asarray(tree['right_children'])
        col=np.asarray(tree['split_indices'])
        val=np.asarray(tree['split_conditions'],dtype='f')
        assert not any(tree['split_type']) and len(l)==len(r)==len(col)==len(val)
        ids=np.zeros(len(x),dtype=int)
        for _ in range(12):
            active=l[ids]>=0
            if not active.any():
                break
            branch=x[rows,col[ids]]<val[ids]
            ids=np.where(active,np.where(branch,l[ids],r[ids]),ids)
        assert np.all(l[ids]==-1)
        y+=val[ids]
        if k==best:
            early=y.copy()
    return early,y,best+1,len(trees)


def inference(prior,model,systems,fractions):
    nn=[]
    x=[]
    for symbols,row in zip(systems,fractions):
        f=prior.transform(symbols,np.asarray(row)[None,:])
        # Emulate NumPy float32 reductions over the author's *sparse* sorted
        # directed edge rows. Dense sums can differ by a few ulps and cross splits.
        active=f[2][0].T.copy()
        np.fill_diagonal(active,False)
        src,dst=np.where(active)
        ea=f[1][0,dst,src]
        f[4][0,3:]=[ea[:,6].mean(),ea[:,6].std(),ea[:,7].mean(),ea[:,7].std(),
                    *[ea[:,j].mean() for j in [0,1,3,4,5]]]
        y,gzt=encode(model,f)
        nn.append(y[0])
        x.append(gzt[0])
    return np.array(nn),np.stack(x)


def examples(out,prior):
    symbols=('Be','Cu','Hf','Ni','Ti','Zr')
    features=prior.transform(symbols,np.array([[.2,.075,.2,.125,.2,.2]]))
    nodes,edge,mask,z,t=features
    pd.DataFrame(nodes[0],index=symbols,columns=['Z100','chi4','r2','m200','g18','period7',
                 'block3','transition','metal','f']).to_csv(out/'fig3_nodes.csv')
    rows=[]
    for i,e in enumerate(symbols):
        for j,f in enumerate(symbols):
            if i==j:
                continue
            a,b=prior.order[e],prior.order[f]
            pmi=prior.pmi[a,b]
            count=prior.count[a,b]
            rows.append(dict(src=e,dst=f,selected=int(mask[0,j,i]),S_phys=prior.phys[a,b],PMI=pmi,
                             count=int(count),PMI_fw=pmi*count/(count+10),
                             **{'e'+str(k):v for k,v in enumerate(edge[0,j,i]) if mask[0,j,i]}))
    pd.DataFrame(rows).to_csv(out/'fig3_pairs.csv',index=False)
    expected={('Be','Ti'),('Hf','Zr'),('Ti','Zr'),('Cu','Ni')}
    assert {(r['src'],r['dst']) for r in rows if r['src']<r['dst'] and r['selected']}==expected
    np.savez_compressed(out/'fig3.npz',nodes=nodes,edges_with_loops=edge,adjacency_with_loops=mask,
                        z=z,t=t,tau=prior.tau)
    assert nodes.shape==(1,6,10) and edge.shape==(1,6,6,11) and t.shape==(1,12) and z.shape==(1,30)
    assert abs(1/11-.091)<.0005 and abs(50/60-.833)<.0005


def run(base,out):
    out.mkdir(parents=True,exist_ok=True)
    checks=[]
    replays=[]
    predictions=[]
    test=csv('data/test_data.csv')
    cols=sorted(set(test.columns)&set(TABLE))
    actual=pd.read_csv(base/'labels.csv')
    for variant,(dir_name,prefix) in VERSIONS.items():
        cp='checkpoints/'+dir_name+'/'
        train=csv(f'data/{prefix}train_data.csv')[cols]
        prior=Prior([tuple(r[r>0].index) for _,r in train.iterrows()])
        if variant=='full':
            examples(out,prior)
        model=read_model(cp)
        systems=[tuple(r[r>0].index) for _,r in test[cols].iterrows()]
        fractions=[r[list(s)].to_numpy(float) for (_,r),s in zip(test.iterrows(),systems)]
        assert all(set(s)<=set(prior.symbols) for s in systems)
        supported=actual.system.map(lambda s:set(s.split('-'))<=set(prior.symbols))
        supported_rows=actual.loc[supported]
        all_sys=systems+[tuple(s.split('-')) for s in supported_rows.system]
        all_fr=fractions+list(supported_rows[['x1','x2','x3']].to_numpy())
        nn,x=inference(prior,model,all_sys,all_fr)
        n=len(test)
        for seed in range(1,8):
            kind='model' if variant=='cutmix' and seed==7 else 'residual'
            reference=csv(cp+f'predictions_residual_stacking_seed{seed}.csv')
            early,full,best,total=predict_residual(x,cp+f'xgb_{kind}_seed{seed}.json')
            assert np.allclose(reference.y_true,test.Dmax)
            y=np.logaddexp(0.,nn+early)
            y_all=np.logaddexp(0.,nn+full)
            check=dict(variant=variant,seed=seed,n=n,n_train=len(train),tau=prior.tau,
                       best_trees=best,total_trees=total,coverage=int(supported.sum()))
            for name,observed,pred in [('nn',reference.y_nn,nn[:n]),('r',reference.r_hat,early[:n]),
                                       ('pred',reference.y_pred,y[:n]),('all',reference.y_pred,y_all[:n])]:
                diff=np.abs(observed.to_numpy()-pred)
                check[name+'_max']=float(diff.max())
                check[name+'_n_1e4']=int((diff<=1e-4).sum())
                check[name+'_mae']=float(diff.mean())
            checks.append(check)
            replays.append(pd.DataFrame(dict(variant=variant,seed=seed,row=np.arange(n)+2,
                            y_true=reference.y_true,y_nn=nn[:n],ref_nn=reference.y_nn,
                            r_hat=early[:n],ref_r=reference.r_hat,pred_mm=y[:n],pred_all=y_all[:n],
                            ref_pred=reference.y_pred)))
            k=n
            for row,ok in zip(actual.itertuples(),supported):
                reason='unseen:'+','.join(sorted(set(row.system.split('-'))-set(prior.symbols)))
                predictions.append(dict(obs_id=row.obs_id,variant=variant,seed=seed,pred_mm=y[k] if ok else np.nan,
                    status='ok' if ok else 'missing',reason='' if ok else reason,
                    y_nn=nn[k] if ok else np.nan,r_hat=early[k] if ok else np.nan,
                    pred_all=y_all[k] if ok else np.nan))
                k+=int(ok)
        print(variant,checks[-1],flush=True)
    pd.DataFrame(checks).to_csv(out/'author_checks.csv',index=False)
    pd.concat(replays).to_csv(out/'author_replay.csv',index=False)
    pd.DataFrame(predictions).to_csv(out/'author_predictions.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    run(**vars(parser.parse_args()))
