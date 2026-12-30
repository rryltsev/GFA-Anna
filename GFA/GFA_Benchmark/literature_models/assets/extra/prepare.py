from pathlib import Path
import json,zipfile,sys,io,re
import numpy as np,openpyxl,pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parents[1]/'src'))
import extra
def xlsx(folder,name):
    with zipfile.ZipFile(p/(folder+'.zip')) as z:
        raw=z.read(folder+'/'+name+'.xlsx')
    return list(openpyxl.load_workbook(io.BytesIO(raw),data_only=True,read_only=True).worksheets[0].values)
def gongdata(filename):
    with zipfile.ZipFile(p/'Gong.zip') as z:
        return pd.read_csv(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('/'+filename+'.csv')))))
def parse_gong(s):
    comp={e:float(c) for e,c in re.findall(r'([A-Z][a-z]?)([0-9.]+)',s)}
    return {e:c/sum(comp.values()) for e,c in comp.items()}
def prepare():
    table=xlsx('descriptors','properties')[1:84]
    elems=[r[0] for r in table]
    def matrix(name,off):
        rows=xlsx('descriptors',name)
        data=np.array([t[off:] for t in rows[off:]],object)
        if off==2:np.fill_diagonal(data,0)
        a=np.array(data,float)
        a[a==9999]=np.nan
        return a
    np.savez(p/'zhou.npz',elements=np.array(elems,dtype=str),props=np.array([[r[2],r[3],r[7]] for r in table],float),
             interaction=matrix('interactionenergy',1),enthalpy=matrix('mixingenthalpy',2))
    d=gongdata('features_trainset_all')
    comps=[parse_gong(s) for s in d.composition]
    el=sorted(set.union(*map(set,comps)))
    x=np.array([[c.get(e,0) for e in el] for c in comps])
    cols=[q for q in d.columns if q.startswith('PymatgenData mean') and 'resistivity' not in q]
    b,_,rank,_=np.linalg.lstsq(x,d[cols].to_numpy(),rcond=None)
    assert rank==len(el)
    gname=[q.split()[-1] for q in cols]
    for i,r in enumerate([2,0,0,8,2,0,5,3]):b[:,i]=b[:,i].round(r)
    pd.DataFrame(b,index=el,columns=gname).to_csv(p/'gong_constants.csv',index_label='element')
    actual=extra.grouped(extra.gong,comps)
    names=[q for q in d.columns if q.startswith('PymatgenData') and 'resistivity' not in q]
    err=abs(d[names].to_numpy()-actual)
    pd.DataFrame(dict(feature=names,n=len(d),max_error=err.max(axis=0),mean_error=err.mean(axis=0))).to_csv(p/'M09_check.csv',index=False)
    rows=xlsx('analysis','Final_dataset_D')
    expected=[];actual=[];logerr=[];miss=[]
    for j,r in enumerate(rows[1:],2):
        try:
            el=r[2].split()
            c=np.array(r[3].split(),float)
            assert len(c)==len(el)
            z=extra.zhou(tuple(el),c[None,:]/sum(c))[0]
            assert np.isfinite(z).all() and all(v is not None for v in r[4:12])
            logerr.append(abs(np.log(r[26])-r[27]))
        except (ValueError,TypeError,AssertionError,AttributeError):
            miss.append(j);continue
        actual.append(z);expected.append(r[4:12])
    err=abs(np.array(actual)-np.array(expected))
    pd.DataFrame(dict(feature=rows[0][4:12],n=len(err),max_error=err.max(axis=0),mean_error=err.mean(axis=0),n_pass_1e8=(err<1e-8).sum(axis=0))).to_csv(p/'M05_check.csv',index=False)
    print('missing',miss,'lnD error',max(logerr))
if __name__=='__main__':prepare()
