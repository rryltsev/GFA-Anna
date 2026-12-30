"""DPN and matched RF on frozen GFA splits. See README.md for settings."""
import os
os.environ["CUBLAS_WORKSPACE_CONFIG"]=":4096:8"
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import sys, time, argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import sklearn
from threadpoolctl import threadpool_limits
from rf_control import ASSETS, ORIGINAL, VOCABULARY, estimator, reference, data
from network import DPN,torch

ROOT=Path(__file__).resolve().parent
SEEDS=(20261228,20261229,20261230)
FRACTIONS=["x1","x2","x3"]
DPN_ID="M10_DPN"
RF_ID="M10_RF"


def read(path):
    return pd.read_csv(path,dtype={"obs_id":str},float_precision="round_trip",encoding="utf-8-sig")


def save(path,rows):
    pd.DataFrame(rows).to_csv(path,encoding="utf-8-sig",float_format="%.17g",index=False,lineterminator="\n")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(elements,values,vocabulary):
    """Build fixed composition vector, never using position or nonphysical inputs."""
    u=np.asarray(values,float)
    if (len(set(elements))!=len(elements) or u.ndim!=2 or u.shape[1]!=len(elements)
            or not np.isfinite(u).all() or (u<0).any() or np.any(abs(u.sum(axis=1)-1.)>1.e-9)):
        raise ValueError("Invalid atomic fractions")
    z=np.zeros((len(u),len(vocabulary)))
    for j,k in enumerate(elements):
        if k not in vocabulary:
            raise ValueError(f"Missing token {k}. Predeclare new elements in --extra-elements and refit.")
        z[:,vocabulary.index(k)]=u[:,j]
    return z


def design(features,vocab):
    x=np.empty((len(features),len(vocab)))
    for system,ii in features.groupby("system").indices.items():
        e=system.split("-")
        r=features.iloc[ii][FRACTIONS].values
        x[ii]=encode(e,r,vocab)
        assert np.array_equal(x[ii],encode(e[::-1],r[:,::-1],vocab))
    return x


def normalize(x):
    return (x/(x.sum(axis=1,keepdims=True)+1.e-8)).astype(np.float32)


def tensor(x,device):
    return torch.as_tensor(x,dtype=torch.float32,device=device)


def exclude(pool,held):
    triples=[set(s.split("-")) for s in held.system.unique()]
    forbidden=pool.system.map(lambda s:any(a.issubset(s.split("-")) for a in triples))
    for k in ("source_group","key"):
        forbidden |= pool[k].isin(held[k])
    return pool[~forbidden & ~pool.index.isin(held.index)]


def partition(u):
    # Decide by size and source key only. No response or model score participates.
    possible=[]
    for source,g in u.groupby("source_group"):
        a=exclude(u,g)
        if len(a)>=2 and len(g)>=2:
            possible.append((abs(len(g)-.2*len(u)),source,a.index.tolist(),g.index.tolist()))
    if not possible:
        raise ValueError("No eligible inner source validation split")
    _,source,a,b=min(possible)
    return source,a,b


def splits(base):
    d=read(base/"labels.csv").set_index("obs_id")
    b=read(base/"training_blocked.csv").set_index("obs_id")
    pool=pd.concat([d,b])
    assert pool.index.is_unique
    for fold in sorted(d.system.unique())+["blocked"]:
        f=read(base/"splits"/(fold+".csv")).set_index("obs_id")
        u=pool.loc[f.index[f.role=="train"]]
        t=d.loc[f.index[f.role=="test"]].drop(columns=["low","high"])
        assert set(t.index)==set(d.index if fold=="blocked" else d.index[d.system==fold])
        assert len(exclude(u,t))==len(u)
        assert len(u)>1 and np.isfinite(u.low).all() and u.low.min()>0
        yield fold,u,t


def optimize(vocab,xx,yy,seed,device,eval_pair=None,epochs=1000):
    """When validation is supplied, choose only the epoch. A separate run refits all rows."""
    torch.manual_seed(seed)
    np.random.seed(seed)
    model=DPN(vocab).to(device)
    opt=torch.optim.AdamW(model.parameters(),lr=.0003,weight_decay=.0001)
    train_x=tensor(normalize(xx),device)
    train_y=tensor(yy,device)
    order_rng=torch.Generator().manual_seed(seed)
    if eval_pair is not None:
        valid_x=tensor(normalize(eval_pair[0]),device)
        valid_y=tensor(eval_pair[1],device)
        denom=(valid_y-valid_y.mean()).square().sum()+1.e-12
    best=-float("inf")
    best_epoch=0
    curve=[]
    for epoch in range(1,epochs+1):
        model.train()
        order=torch.randperm(len(train_y),generator=order_rng).to(device)
        for ix in order.split(64):
            prediction=model(train_x.index_select(0,ix))
            loss=torch.nn.functional.huber_loss(prediction,train_y.index_select(0,ix),delta=1.)+model.laplacian()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),max_norm=1.)
            opt.step()
        if eval_pair is not None:
            model.eval()
            with torch.no_grad():
                r2=(1.-(model(valid_x)-valid_y).square().sum()/denom).item()
            if not np.isfinite(r2):
                raise ArithmeticError("Nonfinite validation score")
            curve.append(r2)
            if r2>best+1.e-5:
                best=r2
                best_epoch=epoch
            if epoch-best_epoch>=100:
                break
    return model.eval(),best_epoch,best,curve


@torch.no_grad()
def infer(model,x,device):
    y=[]
    for j in range(0,len(x),1024):
        y.append(model(tensor(normalize(x[j:j+1024]),device)).cpu().numpy())
    return np.concatenate(y).astype(float)


def save_model(path,model):
    np.savez_compressed(path,**{k:v.detach().cpu().numpy() for k,v in model.state_dict().items()})


def reload_model(path,vocab,device):
    model=DPN(vocab)
    with np.load(path,allow_pickle=False) as z:
        model.load_state_dict({k:torch.from_numpy(z[k]) for k in z.files})
    return model.to(device).eval()


def control(device,out):
    # Imported converter reads only 35 raw buffers at fixed locations after SHA-256 checks.
    import importlib.util
    spec=importlib.util.spec_from_file_location("raw_m10",ASSETS/"m10.py")
    raw=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(raw)
    xx,yy=data("test")
    vals=[]
    for variant,(source,digest,r2) in raw.WEIGHTS.items():
        model=DPN(ORIGINAL)
        model.copy_raw_reference(raw.weights(variant))
        model=model.to(device).eval()
        pred=infer(model,xx,device)
        actual=sklearn.metrics.r2_score(yy,pred)
        err=np.max(abs(pred-raw.forward(xx,variant)))
        assert abs(actual-r2)<.00005 and err<1.e-4
        vals.append(dict(variant=variant,sha256=digest,n=len(xx),reference=r2,R2=actual,
                         max_abs_numpy=err,passed=True))
    save(out/"check_dpn.csv",vals)
    rows=list(reference())
    save(out/"check_rf.csv",[dict(zip("model_id sklearn seed simplex train validation R2 RMSE MAE passed".split(),v)) for v in rows])


def train_fold(u,vocab,device,out,code_digest,cache,history,resume):
    x=design(u[["system",*FRACTIONS]],vocab)
    y=u.low.values.copy()
    train_hash=sha("\n".join(f"{i}|{j:.17g}" for i,j in zip(u.index,y)).encode())
    source,ti,vi=partition(u)
    tr=u.index.get_indexer(ti)
    va=u.index.get_indexer(vi)
    identity=sha(code_digest.encode()+train_hash.encode()+x.tobytes()+json.dumps([vocab,ti,vi]).encode())
    if identity in cache:
        return cache[identity]
    states=[]
    for seed in SEEDS:
        t0=time.perf_counter()
        stem=f"{identity[:20]}_{seed}"
        file=out/"weights"/(stem+".npz")
        meta=file.with_suffix(".json")
        if resume and file.exists() and meta.exists():
            record=json.loads(meta.read_text(encoding="utf8"))
            assert record["identity"]==identity and record["sha256"]==sha(file.read_bytes())
            curve=record.pop("curve")
        else:
            _,epoch,r2,curve=optimize(vocab,x[tr],y[tr],seed,device,(x[va],y[va]))
            assert 0<epoch<=1000
            model,*_=optimize(vocab,x,y,seed,device,epochs=epoch)
            save_model(file,model)
            check=reload_model(file,vocab,device)
            np.testing.assert_allclose(infer(check,x,device),infer(model,x,device),atol=0,rtol=0)
            record=dict(identity=identity,seed=seed,n_train=len(u),train_hash=train_hash,
                        train_ids=" ".join(u.index),inner_train_ids=" ".join(ti),validation_ids=" ".join(vi),
                        validation_source=source,best_epoch=epoch,stopped_epoch=len(curve),
                        inner_r2=r2,weights=file.name,sha256=sha(file.read_bytes()))
            meta.write_text(json.dumps({**record,"curve":curve},indent=2),encoding="utf8")
        history.extend(dict(identity=identity,seed=seed,epoch=j+1,inner_r2=z) for j,z in enumerate(curve))
        rf=estimator(seed).fit(x,y)
        print("Fit",identity[:8],seed,"n",len(u),"epochs",record["best_epoch"],"/",len(curve),
              "seconds",round(time.perf_counter()-t0,2),flush=True)
        states.append((record,rf))
    cache[identity]=states
    return states


def run(args):
    base,out=args.base,args.out
    out.mkdir(exist_ok=True,parents=True)
    (out/"weights").mkdir(exist_ok=True)
    device=args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    vocab=VOCABULARY+sorted(set(args.extra_elements)-set(VOCABULARY))
    sources=[ROOT/"network.py",ROOT/"train.py",ROOT/"rf_control.py",ROOT/"RandomForest.py.txt",
             ASSETS/"M10_models_v2.py.data",ASSETS/"M10_trainer.py.data",ASSETS/"M10_utils.py.data",
             ASSETS/"M10_train_data2.csv",ASSETS/"M10_test_data2.csv",base/"labels.csv",
             base/"training_blocked.csv",*sorted((base/"splits").glob("*.csv"))]
    checksums={os.path.relpath(k):sha(k.read_bytes()) for k in sources}
    recipe={"torch":torch.__version__,"numpy":np.__version__,"sklearn":sklearn.__version__,
            "device":device,"gpu":torch.cuda.get_device_name(0) if device=="cuda" else "",
            "vocabulary":vocab,"seeds":SEEDS,"python":sys.version,"cuda":torch.version.cuda}
    code_digest=sha(b"".join(p.read_bytes() for p in sources[:3])+json.dumps(recipe).encode())
    (out/"recipe.json").write_text(json.dumps({**recipe,"files":checksums},indent=2),encoding="utf8")
    print("Device",device,recipe["gpu"],"vocabulary",len(vocab),flush=True)
    control(device,out)
    seeds=[];fits=[];cache={};history=[];grids=[]
    for fold,u,t in splits(base):
        print("Processing",fold,flush=True)
        states=train_fold(u,vocab,device,out,code_digest,cache,history,args.resume)
        test=t[["system",*FRACTIONS]].sample(frac=1,random_state=SEEDS[0])
        x=design(test,vocab)
        for rec,rf in states:
            seed=rec["seed"]
            model=reload_model(out/"weights"/rec["weights"],vocab,device)
            pred=infer(model,x,device)
            np.testing.assert_allclose(pred,infer(model,x[::-1],device)[::-1],atol=1.e-5,rtol=1.e-5)
            for key,z in [(DPN_ID,pred),(RF_ID,rf.predict(x))]:
                assert np.isfinite(z).all()
                for i,a in zip(test.index,z):
                    seeds.append(dict(fold=fold,obs_id=i,model_id=key,seed=seed,pred_mm=a,status="ok",reason=""))
                for sy,g in test.groupby("system"):
                    unknown=set(sy.split("-"))-set("-".join(u.system).split("-"))
                    meta=(rec if key==DPN_ID else {k:rec[k] for k in ("seed","train_ids","train_hash","n_train")})
                    fits.append(dict(fold=fold,model_id=key,system=sy,**meta,
                                     n_test=len(g),test_ids=" ".join(g.index),unseen=" ".join(sorted(unknown))))
        if fold!="blocked":
            grids.append((fold,states))
        save(out/"seeds.csv",seeds);save(out/"fits.csv",fits);save(out/"history.csv",history)
    assert len(seeds)==2*len(read(base/"labels.csv"))*len(SEEDS)*2
    if args.maps:
        (out/"maps").mkdir(exist_ok=True)
        for sy,states in grids:
            started=time.perf_counter()
            models=[reload_model(out/"weights"/a["weights"],vocab,device) for a,_ in states]
            for n in (100,200,400):
                name=f"{sy}_{n}.npz"
                with np.load(base/"maps"/name,allow_pickle=False) as grid:
                    a=grid["fractions"]
                assert a.shape==(n*n,3)
                x=encode(sy.split("-"),a,vocab)
                fields={DPN_ID:np.mean([infer(model,x,device) for model in models],axis=0)}
                if args.rf_maps:
                    fields[RF_ID]=np.mean([rf.predict(x) for _,rf in states],axis=0)
                assert all(np.isfinite(q).all() for q in fields.values())
                np.savez_compressed(out/"maps"/name,**fields)
            print("Mapped",sy,round(time.perf_counter()-started,2),"seconds",flush=True)
    print("Complete",len(cache),"distinct outer training sets",len(seeds),"seed predictions",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--base",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--device",choices=["cpu","cuda"])
    p.add_argument("--maps",action="store_true")
    p.add_argument("--rf-maps",action="store_true")
    p.add_argument("--resume",action="store_true",help="Reuse own checksum-verified NumPy weights")
    p.add_argument("--extra-elements",nargs="*",default=[])
    with threadpool_limits(1):
        run(p.parse_args())
