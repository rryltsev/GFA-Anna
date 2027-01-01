"""Pilot Al at 3200 K. Heating diagnostic only, independent of the target-temperature review."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from quality import _order
sys.path.pop(0)


def check(folder):
    measurements,frames,cells = [],[],[]
    for step in [0,100,*range(1000,10001,1000)]:
        with np.load(folder/f"s{step:05d}.npz",allow_pickle=False) as z:
            if not np.all(z["Z"]==13):
                raise ValueError("expected aluminium")
            measurements.extend(z["thermo"])
            frames.extend(z["frac"])
            cells.extend(z["cell"])
    v = np.asarray(measurements)
    f,c = np.array(frames),np.array(cells)
    if len(f)!=101 or not np.array_equal(v[:,0],np.arange(0,10001,10)) or not np.all(v[:,7]==3200):
        raise ValueError("incomplete melt")
    order = []
    for j in range(0,101,10):
        q6,solid,cluster = _order(f[j]%1,c[j])
        order.append(dict(ps=j//10,mean_q6=q6,ordered=solid,largest_cluster=cluster))
    msd = {}
    for lag in (10,20,50):
        dr = (f[40+lag:]-f[40:-lag])@c[40:].mean(axis=0)
        dr -= dr.mean(axis=1,keepdims=True)
        msd[str(lag//10)] = float(np.mean(np.sum(dr*dr,axis=2)))
    means = v[v[:,0]>4000,1:4].mean(axis=0).tolist()
    return dict(system="REF-Al-1565/r1",stage="melt only",target_K=3200,interval_ps=[4,10],
                averages=dict(zip(["T_K","P_bar","V_A3_atom"],means)),msd_A2_by_lag_ps=msd,order=order)


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("folder",type=Path)
    cli.add_argument("output",type=Path)
    args = cli.parse_args()
    report = check(args.folder)
    print(report["averages"],report["msd_A2_by_lag_ps"],report["order"][0],report["order"][-1])
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf8",newline="\n")
