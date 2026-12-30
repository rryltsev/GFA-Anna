"""Historical random split and paired holdout with test compositions purged. Diagnostic only."""
import argparse
import json
import time
from pathlib import Path
from zhang import np,pd,torch,nn,net,prepare,fit,encode,infer,SEEDS,ELEMENTS,EPOCHS,BATCH
from train import sha,write
from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score

# In print the training MAE and RMSE coincide. Keep both entries verbatim.
REFERENCE={'train':(.2984,.2984,.9745),'test':(1.4374,2.4061,.8137)}
SEED=SEEDS[0]


def gpu_train(x,y,epochs=EPOCHS):
    # Same model, loss, Adam and RNG as fit(). Replay one whole epoch's CUDA ops
    # with new, seeded permutation indices on each iteration.
    device='cuda'
    torch.manual_seed(SEED)
    model=net().to(device)
    opt=torch.optim.Adam(model.parameters(),lr=.001,capturable=True,fused=True)
    tx=torch.tensor(x,dtype=torch.float32,device=device)
    ty=torch.tensor(y,dtype=torch.float32,device=device)
    indices=torch.empty(len(x),dtype=torch.long,device=device)
    rng=torch.Generator().manual_seed(SEED)
    def permute():
        indices.copy_(torch.randperm(len(tx),generator=rng))
    def epoch():
        for subset in indices.split(BATCH):
            opt.zero_grad(set_to_none=True)
            loss=nn.functional.l1_loss(model(tx[subset])[:,0],ty[subset])
            loss.backward()
            opt.step()
    stream=torch.cuda.Stream()
    stream.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(stream):
        permute()
        epoch()
    torch.cuda.current_stream().wait_stream(stream)
    opt.zero_grad(set_to_none=True)
    graph=torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph):
        epoch()
    for i in range(2,epochs+1):
        permute()
        graph.replay()
        if i%1000==0:
            torch.cuda.synchronize()
            print('epoch',i,flush=True)
    assert all(int(s['step'].item())==epochs*((len(x)+BATCH-1)//BATCH) for s in opt.state.values())
    return model.eval()


def run(inp,out):
    prepare()
    out.mkdir(parents=True,exist_ok=True)
    files=[inp/'z22_matrix.csv',inp/'z22_formulas.csv']
    d,f=[pd.read_csv(path,float_precision='round_trip',encoding='utf-8-sig') for path in files]
    pd.testing.assert_frame_equal(d[['row','formula','Dmax']],f[['row','formula','Dmax']],check_exact=True)
    assert len(d)==1888 and d.row.is_unique and list(d.columns[3:])==ELEMENTS
    x=encode(ELEMENTS,d[ELEMENTS].to_numpy())
    y=d.Dmax.to_numpy()
    assert np.isfinite(y).all() and min(y)>0 and f.key.notna().all()
    device='cuda' if torch.cuda.is_available() else 'cpu'
    metadata=dict(seed=SEED,epochs=EPOCHS,device=device,torch=torch.__version__,
                  hashes={str(path):sha(path.read_bytes()) for path in files+[Path(__file__),Path(__file__).with_name('zhang.py')]})
    i,j=train_test_split(np.arange(len(d)),test_size=385,random_state=SEED)
    review=f.review.to_numpy(bool)
    j2=j[~review[j]]
    i2=i[~review[i]&~f.key.iloc[i].isin(f.key.iloc[j2]).to_numpy()]
    assert set(f.key.iloc[i2]).isdisjoint(f.key.iloc[j2])
    start=time.perf_counter()
    if device=='cuda':
        model=gpu_train(x[i],y[i],epochs=4)
        direct,_=fit(x[i],y[i],SEED,device,epochs=4,graph=False)
        metadata['check_4epochs_max_diff']=max((a-b).abs().max().item() for a,b in zip(model.parameters(),direct.parameters()))
        assert metadata['check_4epochs_max_diff']==0.
    summaries=[]
    all_predictions=[]
    paired=[]
    for variant,train,test in [('random',i,j),('purged',i2,j2)]:
        print('diagnostic',variant,len(train),len(test),flush=True)
        model=(gpu_train(x[train],y[train]) if device=='cuda' else fit(x[train],y[train],SEED,device)[0])
        path=out/(variant+'.npz')
        np.savez(path,**{k:v.detach().cpu().numpy() for k,v in model.state_dict().items()})
        reloaded=net()
        with np.load(path,allow_pickle=False) as archive:
            reloaded.load_state_dict({k:torch.tensor(archive[k]) for k in archive.files})
        z=infer(model,x,device)
        np.testing.assert_array_equal(z,infer(reloaded.eval().to(device),x,device))
        common=set(f.key.iloc[train])&set(f.key.iloc[test])
        pred=f[['row','formula','Dmax','key','review']].copy()
        pred['variant']=variant
        pred['seed']=SEED
        pred['role']='excluded'
        pred.loc[train,'role']='train'
        pred.loc[test,'role']='test'
        pred['overlap']=f.key.isin(common)
        pred['pred_mm']=np.where(pred.role.eq('excluded'),np.nan,z)
        all_predictions.append(pred)
        for role,ids in [('train',train),('test',test),('common_test',j2)]:
            mae,rmse,r2=REFERENCE['train' if role=='train' else 'test']
            a=y[ids]
            v=z[ids]
            row=dict(variant=variant,seed=SEED,split=role,n=len(ids),keys=f.key.iloc[ids].nunique(),
                     overlap_keys=len(common),overlap_rows=int(f.key.iloc[ids].isin(common).sum()),
                     review=int(review[ids].sum()),mae=abs(v-a).mean(),rmse=np.sqrt(np.mean((v-a)**2)),
                     r2=r2_score(a,v),paper_mae=mae,paper_rmse=rmse,paper_r2=r2)
            row.update(delta_mae=row['mae']-mae,delta_rmse=row['rmse']-rmse,delta_r2=row['r2']-r2)
            summaries.append(row)
            if role=='common_test':
                paired.append(row)
            print(row,flush=True)
        write(out/'summary.csv',summaries)
        write(out/'predictions.csv',pd.concat(all_predictions,ignore_index=True))
        metadata[variant]=dict(n_train=len(train),n_test=len(test),train_ids=d.row.iloc[train].tolist(),
                               test_ids=d.row.iloc[test].tolist(),weights_sha256=sha(path.read_bytes()))
    metadata['purged_minus_random_same_test']={k:paired[1][k]-paired[0][k] for k in ['mae','rmse','r2']}
    metadata['elapsed']=time.perf_counter()-start
    (out/'checks.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('PASS',metadata['elapsed'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.input,args.out)
