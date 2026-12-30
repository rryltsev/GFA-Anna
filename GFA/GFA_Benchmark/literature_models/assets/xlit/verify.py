"""Read-only verification of Xiong SI, Durdy centroids and R9 overlap.
Usage from GFA_Benchmark: python -B literature_models/assets/xlit/verify.py --kit <GFA_LIT01>
"""
import sys, csv, json, math, re, argparse
from fractions import Fraction
from itertools import combinations
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"src"))
import xlit

def parse(formula):
    seq = [defaultdict(float)]
    tokens = re.findall(r"[A-Z][a-z]?|[()[\]{}]|[\d.]+(?:e[+-]?\d+)?", formula)
    assert "".join(tokens)==formula.replace(" ",""), formula
    while tokens:
        a = tokens.pop(0)
        if a in "([{":
            seq.append(defaultdict(float))
            continue
        v = seq.pop() if a in ")]}" else {a:1.}
        w = float(tokens.pop(0)) if tokens and tokens[0][0].isdigit() else 1.
        for k,x in v.items():
            seq[-1][k] += w*x
    assert len(seq)==1
    return dict(seq[0])

def norm(f):
    return {k:v/sum(f.values()) for k,v in f.items() if v>0}

def overlap(train,bench):
    results = {}
    for sys, rows in bench.items():
        ids = [i+1 for i,c in enumerate(train) if set(sys).issubset(c)]
        matches = [(i,id) for i in ids for id,x in rows if set(train[i-1])==set(sys)
                   and all(abs(train[i-1][s]-v)<1e-10 for s,v in zip(sys,x))]
        results["-".join(sys)] = [len(ids),matches]
    return results

def centroids(method):
    d=json.loads((HERE/(method+".json")).read_text())[0]
    vec=[]
    for formula in d['formula']:
        f=parse(formula)
        if method=="compVec":
            vec.append([norm(f).get(el,0.) for el in xlit.ORDER])
        else:
            keep={k:v for k,v in f.items() if v>=.05}
            X=np.array(list(keep.values()))
            table=xlit.PROP["DU22_"+method.title()]
            p=np.array([table[k] for k in keep])
            var=p.var(axis=0,ddof=1) if len(keep)>1 else np.full(p.shape[1],np.nan)
            vec.append(np.r_[X@p/X.sum(),X@p,var,np.ptp(p,axis=0)])
    x=np.array(vec)
    missing=int(np.isnan(x).sum())
    x[np.isnan(x)]=np.median(x[:,0])
    z=np.array([x[np.array(d["labels"])==i].mean(axis=0) for i in range(2)])
    return [*x.shape,missing,float(abs(z-np.array(d["centers"])).max())]

def main(kit):
    sys.path.insert(0,str(kit))
    import score,xiong,descriptors
    heats={tuple(sorted(x.split()[:2])):float(x.split()[2]) for x in
           Path("raw/tak.tsv").read_text().splitlines()[1:]}
    rows=list(csv.reader(open("round9/Dmax.csv",encoding="utf-8-sig"),delimiter=";"))[1:]
    bench=defaultdict(list)
    for row in rows:
        bench[tuple(row[1].split("-"))].append((row[0],[float(Fraction(r)) for r in row[4:7]]))
    props={k:dict(zip(["Eea","Tm","Rm","Cp","K","W","Hf","Tb"],v)) for k,v in xlit.S1.items()}
    diff=[]
    for r in score.read(score.ROOT/"data/r9_inputs.csv"):
        e=tuple(r["element_"+i] for i in "123")
        x=[float(r["fraction_"+i]) for i in "123"]
        a=xlit.features(e,[x],heats)
        b=descriptors.make(e,x,props,"X20_RF",heats)
        c=descriptors.make(e,x,props,"X21_C")
        g=xiong.xiong(x,b["K1"],b["Hmix"])
        diff.append([max(abs(v-a[k][0][j]) for j,v in enumerate(d.values()))
                     for k,d in [("X20_RF",b),("X21_C",c)]]+[abs(g[k]-a[k][0]) for k in xlit.GAMMAS])
    print("R9 maximum absolute discrepancy X20_RF, X21_C, gamma1, gamma2, gamma3",np.max(diff,axis=0))
    assert np.max(diff)<1.e-9
    D=xlit.data_table("x21_mmc1.docx")[1:]
    train=[norm(parse(r[0])) for r in D]
    y=np.array([float(r[3]) for r in D])
    print("Appendix I classes",len(train),sum(y<5),sum(y>=5))
    print("Appendix I superset and exact overlaps",overlap(train,bench))
    stats=[]
    for row,c in zip(D,train):
        e=tuple(sorted(c))
        x=[c[k] for k in e]
        s=xlit.entropy(np.array([x]))[0]
        h=sum(4*c[a]*c[b]*heats.get((a,b),np.nan) for a,b in combinations(e,2))
        stats.append((h-float(row[1]),8.314*s-float(row[2]),xlit.R*s-float(row[2])))
    print("Appendix I Hmix, S(R=8.314), S(R=8.31446...) count within 0.001; max abs",
          (np.abs(stats)<=.001).sum(axis=0),np.nanmax(np.abs(stats),axis=0))
    from sklearn.model_selection import KFold,StratifiedKFold
    from sklearn.metrics import accuracy_score,r2_score
    for k in ["X21_C","X21_R"]:
        mask=(y>=1 if k=="X21_C" else y>=5)
        t=[x for x,m in zip(train,mask) if m]
        labels=(y[mask]>=5).astype(int) if k=="X21_C" else y[mask]
        X=xlit._rows(t,{},[k])[k]
        print(k, "finite", np.isfinite(X).all(axis=1).sum(), "of",len(t))
        assert np.isfinite(X).all()
        cv=StratifiedKFold if k=="X21_C" else KFold
        metric=accuracy_score if k=="X21_C" else r2_score
        for seed in [0,1,2]:
            pred=np.zeros(len(labels))
            for a,b in cv(10,shuffle=True,random_state=seed).split(X,labels):
                scaler=xlit.MinMaxScaler().fit(X[a])
                alg=xlit._regressor(k,0).fit(scaler.transform(X[a]),labels[a])
                pred[b]=alg.predict(scaler.transform(X[b]))
            print(k,"OOF diagnostic (split seed, score)",seed,metric(labels,pred))
    dataset=list(csv.DictReader((HERE/"du_unfeaturised.csv").open()))
    print("DU22 rows and most common labels",len(dataset),Counter(r["target"] for r in dataset).most_common(3))
    print("DU22 superset and exact overlaps",overlap([norm(parse(r["formula"])) for r in dataset],bench))
    for m in ["compVec","magpie","oliynyk"]:
        print(m,"n,d,imputations, max |error| centroids k=2",centroids(m))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--kit",type=Path,required=True)
    main(parser.parse_args().kit)
