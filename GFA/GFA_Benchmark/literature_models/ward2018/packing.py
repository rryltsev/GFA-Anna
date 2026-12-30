"""Independent numeric Ward/Magpie packing check from local reference source and tables.
For the tested ternaries the largest cluster size is excluded and only four of the
five nearest distances contribute to the final mean, as in the dated source.
"""
from pathlib import Path
from zipfile import ZipFile
import re,itertools,io,json
from functools import lru_cache
import numpy as np
import pandas as pd
from extract_refs import formula_parts
W=Path(__file__).resolve().parent
out=W/'audit'
with ZipFile(next((W/'reference').glob('magpie-02d83afa*.zip')))as m:
    s=m.read(next(k for k in m.namelist() if k.endswith('/APEAttributeGenerator.java'))).decode()
    ratio=np.array([float(v) for v in re.findall(r'return (0\.\d+|1\.\d+);',s.split('static public double getIdealRadiusRatio')[1])])
    assert len(ratio)==22
    lookup=m.read(next(k for k in m.namelist()if k.endswith('/LookupData.java'))).decode()
    order=list(map(int,re.findall(r'\d+',lookup.split('SortingOrder = new int[]{')[1].split('}')[0])))
    assert len(order)==112
el=pd.read_csv(W/'embedded/elements.csv',index_col=0)
rad=el['MiracleRadius'].to_dict()
@lru_cache(None)
def shells(n,k):
    # non-negative integer site counts with total n
    a=np.array(list(itertools.combinations(range(1,n+k),k-1)),dtype=np.int16)
    return np.diff(a,prepend=np.int16(0),append=np.int16(n+k),axis=1)-1
@lru_cache(512)
def clusters(r):
    if len(r)==1:return np.ones((np.count_nonzero(abs(ratio[:-1]-1)<.05),1))
    a=np.asarray(r)
    lo=np.where(ratio*max(r)/min(r)>=.99)[0][0]
    hi=np.where(ratio*min(r)/max(r)<=1.01)[0][-1]
    q=[]
    for i in range(lo,hi):
        shell=shells(3+i,len(r))
        mean=(shell@a)/(3+i)
        for k,v in enumerate(r):
            chosen=shell[np.abs(ratio[i]/(v/mean)-1)<.01].copy()
            if len(chosen):
                chosen[:,k]+=1
                q.append(chosen/(4.+i))
    return np.vstack(q)if q else np.empty((0,len(r)))
def compute(formula):
    p=formula_parts(formula)
    p.sort(key=lambda q:el.loc[q[0],'Number'])
    x=np.array([v for a,v in p],dtype=float);x/=x.sum()
    r=np.array([rad[a] for a,v in p])
    q=ratio[:-1,None]/(r/(r@x))
    best=q[np.abs(q-1).argmin(axis=0),np.arange(len(p))]
    use=np.sort(sorted(range(len(p)),key=lambda i:(-x[i],order[int(el.loc[p[i][0],'Number'])-1]))[:6])
    c=clusters(tuple(r[use]))
    if len(c):
        ds=np.sqrt(np.sum((c-x[use])**2,axis=1)+sum(x[i]**2 for i in range(len(x))if i not in use))
        vals=np.sort(ds)[:5]
        near=[vals[:min(k,len(vals)-1)].mean()if len(vals)>1 else np.nan for k in (1,3,5)]
    else:near=[1000.]*3
    return near+[x@best,x@abs(1-best)]
def run():
    with ZipFile(W/'Ward2018.zip')as z:
        ref=pd.read_csv(io.BytesIO(z.read('Ward2018/data/dTx/dTx.csv')))
    v=pd.read_csv(W/'embedded/validation.csv',keep_default_na=False)
    got=np.array([compute(f)for f in v.formula])
    name=ref.columns[204:209];expected=ref[name].values
    diff=np.abs(got-expected)
    v=v[['csv_row','raw_formula','formula']].copy()
    v['NComp']=ref.NComp;v['max_delta']=diff.max(axis=1)
    for i,k in enumerate(name):v[k]=got[:,i];v['delta_'+k]=diff[:,i]
    v['match']=v.max_delta<1e-8
    v.to_csv(out/'packing_checks.csv',index=False)
    print(v.groupby('NComp')['match'].agg(['count','sum']))
    print(v.loc[~v.match,['formula','max_delta']].head(10))
    r=pd.read_csv(out/'R9_features_204.csv',encoding='utf-8-sig',float_precision='round_trip')
    r[name]=np.array([compute(f)for f in r.formula])
    assert list(r.columns[3:])==list(ref.columns[:209]) and np.isfinite(r.iloc[:,3:].to_numpy()).all()
    r.to_csv(out/'R9_features_209.csv',encoding='utf-8-sig',index=False,float_format='%.17g')
    (out/'packing.json').write_text(json.dumps(dict(checked=len(v),equal=int(v.match.sum()),ternary=int((v.NComp==3).sum()),
      ternary_match=int(((v.NComp==3)&v.match).sum()),R9_n=len(r),missing=list(ref.columns[209:-1])),indent=2),encoding='utf8')
if __name__=='__main__':run()
