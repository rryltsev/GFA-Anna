"""M10 random-forest reference, following comparison/RandomForest.py at e71de35."""
from pathlib import Path
import csv
import numpy as np
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error

ROOT=Path(__file__).resolve().parent
ASSETS=ROOT.parents[1]/"assets"/"xlit"
ORIGINAL="Li Be B C Mg Al Si P Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Y Zr Nb Mo Pd Ag In Sn La Ce Pr Nd Sm Gd Tb Dy Ho Er Tm Lu Hf Ta W Pt Au".split()
VOCABULARY=ORIGINAL+["Yb"]


def data(split):
    with (ASSETS/f"M10_{split}_data2.csv").open(encoding="utf8") as f:
        entries=csv.DictReader(f)
        assert [k for k in entries.fieldnames if k not in ("index","Dmax")]==ORIGINAL
        rows=list(entries)
    return np.array([[float(row[k]) for k in ORIGINAL] for row in rows]),np.array([float(r["Dmax"]) for r in rows])


def estimator(seed):
    return RandomForestRegressor(n_estimators=500,max_depth=None,min_samples_split=2,
                                 min_samples_leaf=1,max_features="sqrt",bootstrap=False,
                                 n_jobs=1,random_state=seed)


def reference():
    x,y=data("train")
    z,t=data("test")
    for renorm in [False,True]:
        def scale(a):
            return np.clip(a,0,None)/(np.clip(a,0,None).sum(axis=1,keepdims=True)+1.e-8) if renorm else a
        pred=estimator(0).fit(scale(x),y).predict(scale(z))
        metrics=[r2_score(t,pred),np.sqrt(mean_squared_error(t,pred)),mean_absolute_error(t,pred)]
        print("simplex",renorm,len(x),len(z),metrics)
        passed=np.allclose(metrics,[.832985,2.486247,1.642049],rtol=0,atol=5.e-7)
        yield ["M10_RF",sklearn.__version__,0,renorm,len(x),len(z),*metrics,passed]

if __name__=="__main__":
    with (ROOT/("reference_rf_"+sklearn.__version__+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f)
        w.writerow(["model_id","sklearn","seed","simplex","train","validation","R2","RMSE","MAE","pass"])
        w.writerows(reference())
