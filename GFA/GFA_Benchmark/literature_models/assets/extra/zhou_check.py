"""Author matrix consistency and element-order effects. No new training."""
from prepare import xlsx,p,extra
from itertools import permutations
import numpy as np
import pandas as pd

def check(out):
    rows=xlsx('analysis','Final_dataset_D')
    bench=pd.read_csv(p.parents[1]/'kit/data/r9_report.csv')
    _,idx,pr,hh,ee=extra.tables()
    overlaps=[];raw=[];compar=[]
    for j,r in enumerate(rows[1:],2):
        el=tuple(r[2].split());c=np.array(r[3].split(),float);c/=sum(c)
        if 'Ge' in el:
            # Author sheet stores literal zero for the unknown Ge modulus.
            # Reuse radius-only and energy-only columns, recompute entropy at exactly K_Ge=0.
            # This override is confined to this audit, never used for a benchmark.
            k=pr[idx['Ge'],2]
            assert k==0
            try:
                pr[idx['Ge'],2]=1.
                z=extra.zhou(el,c[None,:])[0]
            finally:
                pr[idx['Ge'],2]=k
            ii=[idx[e] for e in el]
            radii,tm,bulk=pr[ii].T
            h=hh[np.ix_(ii,ii)]
            avg=4*(c@h@c)
            hh0=(h-avg)**2
            np.fill_diagonal(hh0,0)
            kt=1.380645e-23*(c@tm)
            xe=3*np.sqrt(2)*z[4]*np.sqrt((c@bulk)*4*np.pi/3*(c@radii)**3*1e-30/kt)
            xc=2*np.sqrt(np.sqrt(c@hh0@c)*1e3/6.0221e23/kt)
            v=xe+xc
            z[5]=-np.sum(c*np.log(c))+1+v/2-np.log(v)+np.log(-np.expm1(-v))-v/2/np.tanh(v/2)
        else:z=extra.zhou(el,c[None,:])[0]
        err=abs(z-np.array(r[4:12],float))
        rowsys=set(el)
        for s in bench.system.unique():
            if set(s.split('-'))<=rowsys:
                overlaps.append(dict(system=s,excel_row=j,formula=r[0],source_D_mm=r[26],source_ref=r[30],source_from=r[31]))
        raw.append(dict(excel_row=j,formula=r[0],author_Ge_zero='Ge' in el,lnD_abs_error=abs(np.log(r[26])-r[27]),**dict(zip(rows[0][4:12],err))))
    ref=pd.DataFrame(raw)
    assert len(ref)==980 and np.isfinite(ref.iloc[:,3:]).all().all() and ref.iloc[:,3:].max().max()<1e-8
    ref.to_csv(out/'M05_author_check.csv',index=False)
    pd.DataFrame(overlaps,columns=['system','excel_row','formula','source_D_mm','source_ref','source_from']).to_csv(out/'M05_overlap.csv',index=False)
    for s,g in pd.read_csv(p.parents[1]/'control/labels.csv').groupby('system'):
        el=s.split('-')
        x=g[['x1','x2','x3']].values
        arr=np.array([extra.zhou([el[k] for k in order],x[:,order]) for order in permutations(range(3))])
        compar.append(dict(system=s,n=len(g),**dict(zip(rows[0][4:12],np.ptp(arr,axis=0).max(axis=0)))))
    pd.DataFrame(compar).to_csv(out/'M05_order.csv',index=False)
    print('n',len(ref),'max residual',ref.iloc[:,3:].max().max())
if __name__=='__main__':check(p)
