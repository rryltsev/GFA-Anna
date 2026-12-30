"""Independent NumPy evaluation for two fixed M10 parameter archives.
Reads only checksummed raw little-endian floating-point arrays. Uses no
external model code and never deserializes data.pkl or Python objects.
Usage from GFA_Benchmark: python -B literature_models/assets/xlit/m10.py --out DIR
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from collections import defaultdict
from itertools import combinations
from zipfile import ZipFile
import argparse
import hashlib
import csv
import numpy as np
from scipy.special import ndtr, expit, softmax

HERE = Path(__file__).resolve().parent
ELEMENTS = "Li Be B C Mg Al Si P Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Y Zr Nb Mo Pd Ag In Sn La Ce Pr Nd Sm Gd Tb Dy Ho Er Tm Lu Hf Ta W Pt Au".split()
WEIGHTS = {
    "base": ("M10_dim=128_k=16_r2=0_8811.pt.data",
             "59ef880274a57adf192f4635697665ac3ef44d8938462a07f70d8c7018800e0e", .8811),
    "mixup": ("M10_r2=0_8941.pt.data",
              "df2d05a3ab10a4fa37b0c2c3f848eb61aee8af3b11ff4f59edfddf662de0982b", .8941),
}


@lru_cache(maxsize=2)
def weights(variant):
    filename, expected, _ = WEIGHTS[variant]
    path = HERE / filename
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Unrecognized weight archive")
    # Raw float32 storage order verified from both public checkpoint metadata sets.
    # Index 6 is the adjacency mask used in the training regularizer only.
    dims = [(45,128),(128,1),128,(45,16),16,1,None,(128,34),128,128,128,1,
            (128,128),128,(128,128),128,(128,128),128,(128,128),128,128,128,
            (512,128),512,(128,512),128,(32,128),32,(128,32),128,128,128,
            (64,128),64,(1,64),1]
    with ZipFile(path) as z:
        return {i: np.frombuffer(z.read("best/data/"+str(i)), "<f4").reshape(shape)
                for i,shape in enumerate(dims) if shape is not None}


def forward(X, variant):
    w = weights(variant)
    def dense(z,k):
        return z @ w[k].T + w[k+1]
    def layer(z,k):
        r = z - z.mean(axis=-1,keepdims=True)
        return r/np.sqrt((r*r).mean(axis=-1,keepdims=True)+1.e-5)*w[k]+w[k+1]
    def gelu(z):
        return z*ndtr(z)
    def heads(z):
        return z.reshape(len(X),46,4,32).transpose(0,2,1,3)

    X = X.astype(np.float32)
    X = X/(X.sum(axis=1,keepdims=True)+1.e-8)
    mean = X@w[3]
    variance = (X[:,:,None]*(w[3]-mean[:,None,:])**2).sum(axis=1)
    entropy = -(X*np.log(X+1.e-12)).sum(axis=1)
    sparsity = (X>1.e-6).mean(axis=1)
    context = dense(np.column_stack((mean,variance,entropy,sparsity)).astype(np.float32),7)
    tokens = np.concatenate((context[:,None,:],w[0]+dense(X[:,:,None],1)),axis=1)
    bias = np.zeros((46,46),np.float32)
    bias[1:,1:] = ((w[3][:,None,:]-w[3])**2)@w[4]+w[5]
    norm = layer(tokens,9)
    q,k,v = (heads(dense(norm,i)) for i in (12,14,16))
    att = q@k.swapaxes(-1,-2)/32**.5 + w[11]*bias
    mask = np.column_stack((np.ones(len(X),bool),X>1.e-6))
    prob = softmax(np.where(mask[:,None,None,:],att,-np.inf),axis=-1)
    tokens += dense((prob@v).transpose(0,2,1,3).reshape(len(X),46,128),18)
    tokens += dense(gelu(dense(layer(tokens,20),22)),24)
    pooled = tokens[:,0,:]*expit(dense(gelu(dense(tokens.mean(axis=1),26)),28))
    return np.logaddexp(0.,dense(gelu(dense(layer(pooled,30),32)),34)[:,0])


def predict(elements, X, variant="base"):
    X = np.asarray(X,float)
    if (X.ndim!=2 or X.shape[1]!=len(elements) or len(set(elements))!=len(elements)
        or not np.isfinite(X).all() or np.any(X<0.) or np.any(abs(X.sum(axis=1)-1.)>1.e-9)):
        raise ValueError("Expected normalized composition")
    missing = [i for i,e in enumerate(elements) if e not in ELEMENTS]
    valid = ~np.any(X[:,missing]>0,axis=1)
    pred = np.full(len(X),np.nan)
    pos = np.flatnonzero(valid)
    for offset in range(0,len(pos),64):
        idx = pos[offset:offset+64]
        Z = np.zeros((len(idx),len(ELEMENTS)))
        for i,el in enumerate(elements):
            if el in ELEMENTS:
                Z[:,ELEMENTS.index(el)] = X[idx,i]
        pred[idx] = forward(Z,variant)
    return pred


def data(name):
    with (HERE/name).open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    Z = np.array([[float(row[k]) for k in ELEMENTS] for row in rows])
    return Z,np.array([float(row["Dmax"]) for row in rows])


def save(path, rows):
    with path.open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(src,out):
    out.mkdir(exist_ok=True,parents=True)
    with src.open(encoding="utf-8-sig") as f:
        rows = list(csv.reader(f,delimiter=";"))[1:]
    systems = defaultdict(list)
    for row in rows:
        systems[row[1]].append((row[0],[float(Fraction(x)) for x in row[4:7]],float(row[7].replace(",","."))))
    records,checks,series,official = [],[],[],[]
    val,actual = data("M10_test_data2.csv")
    with (HERE/"M10_map.csv").open() as f:
        grid = np.array(list(csv.reader(f))[1:],float)
    for variant,(_,digest,ref) in WEIGHTS.items():
        tr,_ = data("M10_"+("mixup_" if variant=="mixup" else "")+"train_data2.csv")
        val_pred = forward(val,variant)
        r2 = 1.-((actual-val_pred)**2).sum()/((actual-actual.mean())**2).sum()
        if abs(r2-ref)>.000051:
            raise ValueError((variant,r2,ref))
        for i,(x,y) in enumerate(zip(actual,val_pred),1):
            official.append(dict(variant=variant,row=i,Dmax_mm=x,pred_mm=float(y)))
        delta = predict(("Al","Cu","Zr"),grid[:,:3],variant)-grid[:,3]
        checks.append(dict(variant=variant,sha256=digest,train_rows=len(tr),validation_rows=len(val),
                           r2_filename=ref,r2_replay=r2,mae_mm=abs(actual-val_pred).mean(),
                           map_rows=len(delta),map_max_abs_mm=abs(delta).max(),
                           map_mae_mm=abs(delta).mean()))
        for system,items in systems.items():
            e = system.split("-")
            X = np.array([a[1] for a in items])
            y = np.array([a[2] for a in items])
            pred = predict(e,X,variant)
            missing = set(e)-set(ELEMENTS)
            ix = [ELEMENTS.index(a) for a in e if a in ELEMENTS]
            sup = [int(np.all(T[:,ix]>0,axis=1).sum()) if not missing else 0 for T in (tr,val)]
            independence = "overlap" if sum(sup) else "unknown"
            for row,value in zip(items,pred):
                records.append(dict(obs_id=row[0],system=system,model_id="M10",variant=variant,
                                    pred_mm=value if np.isfinite(value) else "",
                                    status="unavailable" if missing else "diagnostic",
                                    reason="missing_element:"+",".join(sorted(missing)) if missing else "",
                                    independence=independence,train_supersets=sup[0],validation_supersets=sup[1]))
            if missing:
                continue
            # Ranking uses raw mm; all R9 leaders are untied by the imported predictors.
            np.testing.assert_allclose(pred,predict(e[::-1],X[::-1,::-1],variant)[::-1],atol=2.e-5,rtol=1.e-6)
            scoring=[.5+.5*np.sign((y[i]-y[j])*(pred[i]-pred[j]))
                     for i,j in combinations(range(len(y)),2) if y[i]!=y[j]]
            pairs=list(combinations(range(len(y)),2))
            high=max(pred[i]+pred[j] for i,j in pairs)
            winners=[max(y[i],y[j]) for i,j in pairs if pred[i]+pred[j]==high]
            series.append(dict(system=system,variant=variant,independence=independence,n=len(y),
                               pairs=len(scoring),C=np.mean(scoring),hit2=np.mean(np.array(winners)==y.max()),
                               regret_mm=y.max()-np.mean(winners),mae_mm=abs(y-pred).mean()))
    print(checks)
    save(out/"m10_predictions.csv",records)
    save(out/"m10_checks.csv",checks)
    save(out/"m10_series.csv",series)
    save(out/"m10_validation.csv",official)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--src",type=Path,default=Path("round9/Dmax.csv"))
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    main(args.src,args.out)
