"""Join independent readings without access to property models or scores."""
import csv
import numpy as np
from pathlib import Path
root=Path("../..")
header=(root/"expansion/iron/primary.tsv").read_text(encoding="utf-8-sig").splitlines()[0].split("\t")
A=list(csv.DictReader(open("er_raw.csv",encoding="utf8")))
B=list(csv.DictReader(open("../early/Er_reader2.csv",encoding="utf-8-sig")))
assert len(A)==len(B)==21
# Lu et al., Table 1, p.1636. Tx computed from reported Tg and delta Tx.
table={(71.5,3.5,25):(1,807,25,1438),(71,4,25):(2,836,30,1439),
(70,4,26):(3,841,30,1452),(69,3.5,27.5):(4,850,25,1486),(68.5,4,27.5):(5,855,27,1469)}
col=("Co","Er","B")
out={"primary":[],"approx":[]}
comparison=[]
seen=set()
for a,b in zip(A,B):
    u=np.array([float(a[c]) for c in col])
    v=np.array([float(b[c]) for c in col])
    t=np.round(u*2)/2
    assert (t==[float(b[c+"_grid"]) for c in col]).all() and t.sum()==100
    assert a["Dmm"]==b["Dmm"] and max(abs(v-u))<.05
    assert tuple(t) not in seen
    seen.add(tuple(t))
    err=max(abs(t-u).max(),abs(t-v).max())
    category="primary" if err<=.10 else "approx"
    index=int(a["id"])
    key=dict(source="Lu24",file="ErEN.pdf",doi="10.1007/s40195-024-01722-z",page="1635",
             location=f"F1a.{index:02d}",method="Cu_mould_Ar_rod_XRD_CuKa",
             formula="".join(c+f"{z:g}" for c,z in zip(col,t)),Dmm=a["Dmm"])
    if a["Dmm"]=="1":
        assert tuple(map(float,a["known"].split('/')))==tuple(t)
        row,tg,dt,tl=table[tuple(t)]
        key.update(location=key["location"]+f"|T1.{row}",page="1635-1636",Tg=tg,Tx=tg+dt,Tl=tl,temperature_unit="K")
    out[category].append(key)
    comparison.append(dict(id=index,formula=key["formula"],Dmm=a["Dmm"],category=category,
                           max_reader_difference=max(abs(v-u)),max_grid_shift=err))
assert len(out["primary"])==14 and len(out["approx"])==7
for name,items in out.items():
    with open(name+".tsv","w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=header,delimiter="\t"); w.writeheader(); w.writerows(items)
with open("er_checks.csv","w",encoding="utf-8-sig",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(comparison[0])); w.writeheader(); w.writerows(comparison)
print(len(out["primary"]),len(out["approx"]),max(q["max_reader_difference"] for q in comparison))
