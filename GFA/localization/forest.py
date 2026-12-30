"""Перенос RF. Данные скачиваются при явном вызове get_data() без локального пути."""
from pathlib import Path
from hashlib import sha256
import re, urllib.request
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from bench import SYSTEMS, TRANSFER

URL=("https://huggingface.co/datasets/foundry-ml/dataset_metallicglass_dmax/"
     "resolve/dfdbdbf1b873b56e4768120357e46b86146c8aa5/data/train-00000-of-00001.parquet")
DIGEST="cd9a1341dfe5720259852ed44bbbc9bc7c4883eaef270a9ab76550ae2f0e597e"
EXCLUDE={"10.1016/j.jallcom.2011.11.073","10.1016/j.jnoncrysol.2018.02.030",
         "10.1557/jmr.2009.0348","10.1179/143307511x13109310554562",
         "10.1016/j.msea.2006.02.429","10.1016/j.commatsci.2016.02.037",
         "10.1016/j.jallcom.2006.01.104"}
BLOCKED=[frozenset(x) for x in (*SYSTEMS,TRANSFER)]


def get_data(path=None):
    p=Path(path or 'cache/mdf.parquet')
    if path is None and not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(URL,timeout=45) as response:
            b=response.read()
        if sha256(b).hexdigest()!=DIGEST:
            raise ValueError("Загруженный файл MDF не совпал с зафиксированной версией")
        p.write_bytes(b)
    if sha256(p.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError("Контрольная сумма MDF не совпала")
    return pd.read_parquet(p,columns=['Composition','Reference','Dmax_[mm]'])


def parse(s):
    tokens=re.findall(r'([A-Z][a-z]?)([.0-9]*)',s)
    if ''.join(a+b for a,b in tokens)!=s:
        raise ValueError(s)
    row={}
    for a,b in tokens:
        row[a]=row.get(a,0)+float(b or 1)
    total=sum(row.values())
    if abs(total-100)>0.011 or min(row.values())<=0:
        raise ValueError(s)
    return {k:round(v/total,10) for k,v in row.items()}


def train_frame(raw,strict=False):
    df=raw.copy()
    comp=df.Composition.map(parse)
    cols=sorted(set().union(*comp))
    assert len(cols)==45 and len(df)==998
    chem=comp.map(frozenset)
    doi=df.Reference.str.strip().str.lower()
    is_test=chem.map(lambda c:any(t<=c if strict else t==c for t in BLOCKED))
    keep=~is_test & ~doi.isin(EXCLUDE)
    assert not any(t in BLOCKED for t in chem[keep]) and not doi[keep].isin(EXCLUDE).any()
    if strict:
        assert not any(b<=t for t in chem[keep] for b in BLOCKED)
    X=pd.DataFrame(comp.tolist(),index=df.index).reindex(columns=cols).fillna(0)
    X["diameter"]=df["Dmax_[mm]"]
    fit=X[keep].groupby(cols,as_index=False,sort=True).diameter.median()
    assert np.isfinite(fit.to_numpy()).all() and (fit.diameter>0).all()
    stats=dict(raw=len(df),chemistry_rows={k[1]+"/"+k[0]:int((chem==frozenset(k)).sum()) for k in (*SYSTEMS,TRANSFER)},
               excluded_by_chem=int(is_test.sum()),excluded_by_doi_only=int((~is_test & doi.isin(EXCLUDE)).sum()),
               before_dedup=int(keep.sum()),after_dedup=len(fit),features=len(cols),strict=strict)
    return fit[cols],fit.diameter,stats


def train(raw,strict=False,seed=0):
    X,y,stats=train_frame(raw,strict)
    reg=RandomForestRegressor(n_estimators=500,max_features="sqrt",bootstrap=False,
                              min_samples_leaf=1,random_state=seed,n_jobs=8)
    reg.fit(X.to_numpy(),y.to_numpy())
    return reg,list(X),stats


def predict(fit,elements,at):
    reg,cols,_=fit
    c=np.atleast_2d(at)/100
    assert np.allclose(c.sum(axis=1),1) and c.shape[1]==len(elements)
    X=np.zeros((len(c),len(cols)))
    X[:,[cols.index(el) for el in elements]]=c
    return reg.predict(X)
