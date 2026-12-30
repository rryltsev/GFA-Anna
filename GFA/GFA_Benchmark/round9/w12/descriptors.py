from round9.w12.normalize import unpack
from round9.w12.rescan import W,rd,save,N
import numpy as np,pandas as pd,itertools,sys
f=W/'catalog/r01_BMG_PCA.xlsx_-_Sheet1.csv'
def calibration():
    a=rd(f);x={}
    for i,s in enumerate(a.iloc[:410,1]):
        try:x[i]=unpack(s)
        except ValueError:pass
    m=pd.DataFrame(x).T.fillna(0)
    values=a.iloc[:,2:-1].astype(float).values
    y=values/values[:410].std(axis=0)
    ii=m.index.to_numpy();j=ii
    for loop in range(5):
        w=np.linalg.lstsq(m.loc[j],y[j],rcond=None)[0]
        e=np.abs(m.values@w-y[ii]).max(1)
        j=ii[e<=max(1e-5,np.percentile(e,85))]
    keep=m.loc[j].gt(0).any(axis=0).values
    assert np.linalg.matrix_rank(m.loc[j])==keep.sum()
    return a,y,m,j,pd.DataFrame(w[keep],index=m.columns[keep])
def plane(y,coef):
    hits=[]
    for a,b,c in itertools.combinations(range(len(coef)),3):
        v=y-coef.values[c]
        t=coef.values[[a,b]]-coef.values[c]
        z=v@np.linalg.pinv(t)
        err=abs(z@t-v).max(axis=1)
        mask=(z.min(axis=1)>=1e-4)&(z.sum(axis=1)<=.9999)&(err<1e-5)
        for i in np.where(mask)[0]:
            hits.append([1+i,'-'.join(sorted(coef.index[[a,b,c]])),float(err[i]),list(z[i])])
    return pd.DataFrame(hits,columns=['id','hypothesis','residual','z'])
def main(record=False):
    a,y,m,j,c=calibration()
    assert len(a)==594 and a.iloc[410:,1].eq('').all()
    assert len(j)==395 and len(c)==37
    b=plane(y,c).drop(columns='z')
    assert not b.id.duplicated().any()
    mask=set((N.parents[1]/'round8/mining/excluded.txt').read_text().splitlines())
    b['covered']=b.hypothesis.isin(mask)
    o=b[b.id>410]
    assert len(o)==49 and o.covered.all()
    reference={i+1:'-'.join(sorted(row.index[row>0])) for i,row in m.iterrows()}
    assert sum(len(s.split('-'))==3 for s in reference.values())==126
    assert all(reference[row.id]==row.hypothesis for row in b.itertuples() if row.id<=410)
    result=pd.DataFrame({'id':np.arange(1,595),'named':a.iloc[:,1].ne(''),'parsed_system':[reference.get(k,'')for k in range(1,595)],'calibration':np.isin(np.arange(594),j),'duplicate_descriptor':a.duplicated(list(a.columns[2:-1]),keep=False)})
    result=result.merge(b,how='left').fillna('')
    save(result,'R01_descriptor_screen',record)
    print('R01 consistency diagnostic only. Named matches',len(b)-len(o),'unnamed plane matches',len(o),'all masked')
if __name__=='__main__':main('--record'in sys.argv)
