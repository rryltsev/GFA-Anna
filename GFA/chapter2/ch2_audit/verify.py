"""Compare the audit and the main engine series by series, including all censored observations."""
from check import *
results=d/'results'
scores=pd.read_csv(p/'series.csv')
use=b[b.series.isin(scores.series)]
assert len(use)==141 and len(use.drop_duplicates(['system','at']))==133
use.drop(columns=['x']).to_csv(p/'included.csv',index=False,encoding='utf-8-sig')
b[~b.series.isin(scores.series)].drop(columns=['x']).to_csv(p/'excluded.csv',index=False,encoding='utf-8-sig')
for name,g in scores.groupby('method'):
    if name=='P': ref=P
    else:
        rule='rank2' if name[-1]=='s' else 'rank12'
        model=name[:-1]
        if model in ['Gallego','Toop']:
            ref=pd.read_csv(results/'printed.csv').query('version==@model and rule==@rule')
        else:
            ref=pd.read_csv(results/(model+'_detail.csv')).query('method==@rule')
    q=g.merge(ref,on=['system','series'],validate='one_to_one',suffixes=('_audit','_main'))
    assert len(q)==14
    for col in ['distance','C','pairs']:
        assert np.allclose(q[col+'_audit'],q[col+'_main'],rtol=0.,atol=1.e-6)
r=pd.read_csv(p/'rounded.csv').query("step==1 and method=='thirdd'").iloc[0]
assert r.hits==9 and round(r.d,2)==4.37
r=pd.read_csv(p/'metrics.csv').query("subset=='n5' and method=='thirdd'").iloc[0]
assert (r.J,r.N,r.hits,round(r.d,2))==(8,121,5,5.57)
print('Audit passed. All 11 methods agree in 14 groups.')
