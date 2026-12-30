"""Independent, read-only check: python independent.py PATH_TO_PROJECT.

Only PyArrow is external, solely for reading a Parquet column. No imports
from the experiment scripts, no use of derived metrics or rankings.
"""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
from statistics import mean
import csv
import json
import os
import sys

for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key] = "1"

folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")


def rows(name):
    with (folder/name).open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


for name, expected in json.loads((folder/"prediction_hashes.json").read_text(encoding="utf-8")).items():
    assert sha256((folder/name).read_bytes()).hexdigest() == expected, name

def abc(row, grid=False):
    return tuple(float(row[("grid_" if grid else "")+s]) for s in "abc")

def d(x,y):
    # L-infinity is exactly half the Manhattan distance for 3 parts.
    return max(abs(a-b) for a,b in zip(x,y))


zr = ("Ni","Co","Cu")
cand = defaultdict(dict)
formula = {}
for r in rows("candidate_list.csv"):
    cand[r["system"]][r["id"]] = abc(r)
    formula[r["formula"]] = r["id"]
obs = {r["id"]:(int(r["mm"]),r["relation"]=="lt") for r in rows("data/observations.csv")}
if "Mg" in cand:
    import pyarrow.parquet as pq
    source = pq.ParquetFile(folder/"cache/mdf.parquet").read(
        columns=["Reference","Composition","Dmax_[mm]"], use_threads=False)
    for r in source.to_pylist():
        if r["Reference"].lower().strip()=="10.1016/j.msea.2006.02.429" and r["Composition"] in formula:
            obs[formula[r["Composition"]]]=(Fraction(str(r["Dmax_[mm]"])),False)
assert set(obs)==set(formula.values())
best = {s:max(obs[q][0] for q in cand[s]) for s in cand}
target = {s:[cand[s][q] for q in cand[s] if obs[q]==(best[s],False)] for s in cand}
print("Maxima",best,target)
target["Wada"]=[(56.,28.,16.)]
def error(s,point):
    return min(d(point,b) for b in target[s])

dist=defaultdict(list)
raw=defaultdict(list)
centers=defaultdict(list)
for r in rows("predictions.csv"):
    m,run,s = r["model"],r["run"],r["system"]
    if r["status"]!="ok" or m=="Medoid":
        continue
    if m=="Random":
        n = round(100/float(r["step"]))
        ds = [error(s,(i*100/n,j*100/n,(n-i-j)*100/n)) for i in range(1,n-1) for j in range(1,n-i)]
        dist[run,m,s].append(mean(ds))
        continue
    centers[run,m,s].append(abc(r))
    for tag in ([s,"Wada"] if s=="Co" else [s]):
        dist[run,m,tag].append(error(tag,abc(r,True)))
        raw[run,m,tag].append(error(tag,abc(r)))

means = {key:mean(v) for key,v in dist.items()}
print("Model     Ni Co Cu avg Mg Wada")
for m in sorted({k[1] for k in means}):
    group = [means.get(("base",m,s),float("nan")) for s in (*zr,"Mg","Wada")]
    print(f"{m:10}",*(f"{q:9.4f}" for q in (*group[:3],mean(group[:3]),*group[3:])))
for run in ("base","fine","takeuchi","strict"):
    for m in ("P_HSS","Theta1"):
        delta = [means[run,"Theta2",s]-means[run,m,s] for s in zr]
        dr = [mean(raw[run,"Theta2",s])-mean(raw[run,m,s]) for s in zr]
        print(run, "Theta2 -",m,delta,mean(delta),"raw",dr,mean(dr))
for prefix in ("Gallego","Toop","Theta"):
    six = [[means["base",prefix+str(i),s] for i in range(1,7)] for s in zr]
    choices = [mean(x) for x in product(*six)]
    rank2 = mean(x[1] for x in six)
    print(prefix,"ranks",[[1+sum(k<v for k in line) for v in line[:2]] for line in six],
          "n",len(choices),"mean",mean(choices),"min",min(choices),"rank2",rank2,
          "as good",sum(t<=rank2 for t in choices))


def best_sets(cost,k):
    threshold = sorted(cost.values())[k-1]
    epsilon = 1e-10 * max(1, abs(threshold))
    mandatory = [q for q,v in cost.items() if v<threshold-epsilon]
    tied = [q for q,v in cost.items() if abs(v-threshold)<=epsilon]
    return [tuple(mandatory)+extra for extra in combinations(tied,k-len(mandatory))]


def assess(s,cost,k):
    best_d = best[s]
    alternatives = best_sets(cost,k)
    hit, lo, hi = 0, 0, 0
    for ids in alternatives:
        achieved=max(obs[q][0] for q in ids)
        hit+=int(achieved==best_d)
        lo+=best_d-achieved
        hi+=best_d-max(0 if obs[q][1] else obs[q][0] for q in ids)
    return tuple(Fraction(a,len(alternatives)) for a in (hit,lo,hi))


tab = {r["id"]:r for r in rows("data/tabulated_indices.csv")}
scores = defaultdict(dict)
for r in rows("scores.csv"):
    if r["rule"]=="direct" and r["center"]=="0":
        scores[r["run"],r["model"],r["system"]][r["id"]] = float(r["score"])*(-1 if r["direction"]=="max" else 1)
for run in ("base","fine","takeuchi","strict"):
    for s in ("Ni","Co","Mg"):
        if s not in cand:
            continue
        local = cand[s]
        medoid_cost = {q:sum(d(pt,p) for p in local.values()) for q,pt in local.items()}
        centers[run,"Medoid",s] = [local[ids[0]] for ids in best_sets(medoid_cost,1)]
        names = ["H","P_HS","P_HSS","Rc","RF","Theta1","Theta2","Random","Medoid"]
        if s!="Mg":
            names+=["Gallego1","Gallego2","Toop1","Toop2","Table_Hmix","Table_PHSS"]
        for m in names:
            for rule in ("direct","center"):
                if m.startswith("Table"):
                    if rule=="center":
                        continue
                    costs = [{q:float(tab[q][m[6:]]) for q in local}]
                elif m=="Random":
                    costs = [{q:0 for q in local}]
                elif rule=="direct" and scores[run,m,s]:
                    costs = [scores[run,m,s]]
                else:
                    costs = [{q:d(v,p) for q,v in local.items()} for p in centers[run,m,s]]
                output = []
                for k in (1,3):
                    hit,lo,hi = map(mean,zip(*(assess(s,c,k) for c in costs)))
                    if m=="Random":
                        n=len(local)
                        assert hit==1-Fraction(comb(n-len(target[s]),k),comb(n,k))
                    loss = str(lo) if lo==hi else f"({lo},{hi}]"
                    output.append(f"{hit!s:7} {loss:17}")
                if run=="base" or m in ("Theta2","RF"):
                    print(f"{run:8} {rule:6} {s} {m:11}","  ".join(output))
