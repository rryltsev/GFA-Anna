"""Read signed inputs and compare tables on local repeat runs."""
import numpy as np,pandas as pd,itertools,math,sys,json
from round9.w13.design import P,R,prev,js,sha,write,D,W,U,S,register
from round8.strict import data,parse,key,normalize
from gfa_bench.metrics import top,win,take,chance
def table(p):return pd.read_csv(p,float_precision='round_trip',keep_default_na=False,na_values=[''],dtype={'obs_id':str,'lower':str,'higher':str})
def old(name):return table(R/(name+'.csv'))
def get(name):return table(D/(name+'.csv'))
def save(name,t,record):
    f=D/(name+'.csv')
    t=t.reset_index(drop=True)
    if record:t.to_csv(f,index=False,encoding='utf-8-sig',float_format='%.17g')
    stored=table(f)
    assert len(t)==len(stored)and list(t)==list(stored),name
    for k in t:
        if t[k].dtype.kind in 'if':
            np.testing.assert_allclose(stored[k],t[k],rtol=1e-12,atol=1e-12,equal_nan=True,err_msg=name+' '+k)
        else:
            assert t[k].fillna('').astype(str).equals(stored[k].fillna('').astype(str)),(name,k)
def fixed():
    g,_=data()
    t=pd.read_csv(U/'Dmax_fixed.csv',sep=';',float_precision='round_trip')
    assert len(t)==120 and g.obs_id.tolist()==t.obs_id.tolist() and t.duplicate_group.is_unique
    assert not g.system.isin((R/'mining/excluded.txt').read_text().splitlines()).any()
    assert np.allclose(g.low,g.high) and (g.low>0).all()
    for c in t:
        if c in ['x1','x2','x3','low']:np.testing.assert_allclose(g[c],t[c],rtol=0,atol=1e-14)
        else:assert (t[c]==g[c]).all(),c
    for r in t.itertuples():
        x=parse(r.formula)
        total=100.1 if r.formula in {'Mg45.5Cu36.4Yb18.2','Mg40.8Cu36.4Yb22.9','Mg36.4Cu27.3Yb36.4'} else 100.
        assert abs(sum(x.values())-total)<1e-9
        assert len(x)==3 and min(x.values())>0 and '-'.join(sorted(x))==r.system and r.duplicate_group==key({k:x[k]/sum(x.values())for k in sorted(x)})
        np.testing.assert_allclose([x[e]/sum(x.values())for e in sorted(x)],[r.x1,r.x2,r.x3],atol=1e-10,rtol=0)
    return g
def cases(g):
    yield 'all',g
    for i,doi in enumerate(sorted(g.originating_doi.unique()),1):
        yield 'drop_'+str(i),g[g.originating_doi!=doi].reset_index(drop=True)
    yield 'without_fig4',g[~g.formula.isin(['Co63W21B16','Co56W28B16'])].reset_index(drop=True)
def rank(x,y):
    i,j=np.where(y[:,None]<y)
    return win(x,i,j)/len(i),top(x,2,y==max(y))
