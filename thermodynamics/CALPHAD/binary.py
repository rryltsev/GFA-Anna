"""Расчёт интегральных энтальпий смешения бинарных жидкостей. Python 3.9+."""
from collections import defaultdict
from math import log, sqrt
from statistics import mean
from pathlib import Path
import csv
import re

DIR=Path(__file__).resolve().parent

def read(name):
    with (DIR/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (DIR/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def parameters():
    d=defaultdict(list)
    for row in read("coefficients.csv"):
        key=(row["system"],row["role"],row["model"])
        assert int(row["k"])==len(d[key])
        d[key].append(tuple(float(row[t]) for t in "abcde"))
    return d

def interaction_h(T,coefs):
    """L − T·dL/dT, Дж/моль атомов."""
    return [a-c*T-d*T*T+2*e/T for a,b,c,d,e in coefs]

def rk(x,y,L):
    """Вклад пары в Гиббсову энергию или энтальпию, кДж/моль атомов."""
    return x*y*sum(val*(x-y)**i for i,val in enumerate(L))/1000

def binary(x,y,T,coefs):
    assert abs(x+y-1)<1e-9 and 0<=min(x,y)<=1 and T>0
    h=rk(x,y,interaction_h(T,coefs))
    def g(t):
        return rk(x,y,[a+b*t+c*t*log(t)+d*t*t+e/t for a,b,c,d,e in coefs])
    step=0.01
    numerical=g(T)-T*(g(T+step)-g(T-step))/(2*step)
    assert abs(h-numerical)<1e-6
    return h,numerical

def stats(rows):
    out={"n":len(rows)}
    for method in ("CALPHAD","Miedema","GRACE"):
        errors=[float(row["H_"+method])-float(row["H_ref"]) for row in rows]
        out["MAE_"+method]=mean(map(abs,errors))
        out["RMSE_"+method]=sqrt(mean(e*e for e in errors))
        out["ME_"+method]=mean(errors)
    return out

def main():
    data=read("inputs.csv")
    points=[]
    summary=[]
    for (system,role,model),coefs in parameters().items():
        sub=[]
        for r in data:
            if r["system"]!=system:
                continue
            parts=re.findall(r"([A-Z][a-z]?)([0-9.]+)",r["composition"])
            assert len(parts)==2 and "-".join(p[0] for p in parts)==system
            x,y=(float(p[1]) for p in parts)
            h,check=binary(x,y,float(r["T"]),coefs)
            sub.append(dict(**r,role=role,model=model,H_CALPHAD=h,err_CALPHAD=h-float(r["H_ref"]),delta_check=h-check))
        summary.append(dict(system=system,role=role,model=model,**stats(sub)))
        points.extend(sub)
    base=[r for r in points if r["role"]=="main"]
    assert len(base)==len(data)==len({r["idx"] for r in base})
    main_rows=[r for r in summary if r["role"]=="main"]
    summary.append(dict(system="all_points",role="main",model="mixed",**stats(base)))
    summary.append(dict(system="mean_system_metrics",role="main",model="mixed",n=len(main_rows),
                        **{k:mean(r[k] for r in main_rows) for k in stats(base) if k!="n"}))
    write("points.csv",points)
    write("summary.csv",summary)
    print("Число точек в основной серии",len(base))
    print("Максимальное расхождение между формулой и численной производной, кДж/моль атомов",max(abs(r["delta_check"]) for r in points))

if __name__=="__main__":
    main()
