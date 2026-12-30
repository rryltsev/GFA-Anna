"""Run from GFA_Benchmark in local benchmark environment."""
from pathlib import Path
import csv, json, hashlib
from collections import Counter
from itertools import permutations
from expansion.cohort import historic,interval,key,parse,normalize
T=Path("round3/transition")

def read(f):
 return list(csv.DictReader((T/f).open(encoding="utf-8-sig"),delimiter="\t"))

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

blocked,dois,compositions,_=historic()
for obj,col in [("registration.json","excluded"),("expansion/locked.json","systems")]:
 blocked.update(json.loads(Path(obj).read_text(encoding="utf-8-sig"))[col])
download=[json.loads(v) for v in (T/"download.jsonl").read_text(encoding="utf8").splitlines()]
for f in ["ErEN.pdf","ErFigChina.jpg","Er.html","Ir_Wang19_CAS.pdf","CN108977737A.pdf","TaNiCo.pdf","Yuan11CN.pdf","WangAb.jpg","Wang151.gif"]:
 assert any(v["path"]==f and v.get("sha256")==sha(T/f) for v in download),f
out=[]
groups={"main":read("primary.tsv"),"approx":read("primary.tsv")+read("approx.tsv"),
        "patent":read("supplemented.tsv"),"journal":read("ir_unconfirmed.tsv")}
for name,g in groups.items():
 s={"-".join(sorted(parse(a["formula"]))) for a in g}
 assert len(s)==1 and not s.intersection(blocked)
 assert not any(r["doi"].lower() in dois for r in g)
 assert not any(key(normalize(parse(r["formula"]))) in compositions for r in g)
 assert len({r["formula"] for r in g})==len(g)
 v=[interval(a["Dmm"]) for a in g]
 comp=sum(h<l2 or (h==l2 and (op or op2)) for (_,h,_,op),(l2,_,op2,_) in permutations(v,2))
 assert comp=={"main":45,"approx":80,"patent":0,"journal":1}[name]
 out.append(dict(scope=name,system=s.pop(),n=len(g),ordered_pairs=comp,counts=dict(Counter(r["Dmm"] for r in g))))
old={r["formula"] for r in groups["patent"]}&{r["formula"] for r in groups["journal"]}
assert len(old)==5
data=dict(groups=out,shared_Ir=sorted(old),sha256={p.name:sha(p) for p in T.glob("*.tsv")},status="pass")
(T/"checks.json").write_text(json.dumps(data,indent=2),encoding="utf8")
print(data)
