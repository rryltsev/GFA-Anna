"""Xiong et al. (2020), DOI 10.1016/j.matdes.2019.108378, Eq. 21-23 and Fig. 6a.
The inputs are fractions, mean K in W/(m K), Hmix in kJ/mol. No guessed tables.
"""
import math,argparse
from score import read,write,index,ROOT

def entropy(x):
    if not all(math.isfinite(c) and c>=0 for c in x) or not math.isclose(math.fsum(x),1,rel_tol=0,abs_tol=1.e-12):
        raise ValueError('atomic fractions must sum to one')
    return -math.fsum(c*math.log(c) for c in x if c>0)

def xiong(x,K=None,h=None):
    s=entropy(x)
    if s<=0: raise ValueError('positive entropy required')
    row={'gamma1':math.exp(-6/s)}
    if K is None and h is None: return row
    if K is None or not math.isfinite(K) or K<=0:raise ValueError('invalid average conductivity')
    row['gamma2']=K*math.exp(-7/s**2)
    if h is None:return row
    if not math.isfinite(h):raise ValueError('invalid Hmix')
    u=1917-1744*s
    a=7+(h+28)**2
    if u>=0:
        e=math.exp(-u)
        corr=(K*s-78)*e/(1+a*e)
    else:
        corr=(K*s-78)/(a+math.exp(u))
    row['gamma3']=s**3+corr
    row['D3_mm']=1.006*row['gamma3']-.1746
    return row

def generate(rows,variant='gamma1',props=None):
    data=index(rows)
    if variant!='gamma1':
        if not props:raise ValueError('provide independently checked K_mean and where needed Hmix')
        if data.keys()!=props.keys():raise ValueError('properties ID mismatch')
    for i,r in data.items():
        x=[float(r['fraction_'+str(j)]) for j in (1,2,3)]
        k=float(props[i]['K_mean']) if variant!='gamma1' else None
        h=float(props[i]['Hmix']) if variant=='gamma3' else None
        ans=xiong(x,k,h)
        yield {'obs_id':i,'score':ans[variant],'pred_mm':ans.get('D3_mm','')}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out')
    p.add_argument('--inputs',default=ROOT/'data/r9_inputs.csv')
    p.add_argument('--variant',choices=['gamma1','gamma2','gamma3'],default='gamma1')
    p.add_argument('--properties',help='CSV: obs_id,K_mean,Hmix. Use author tables, record provenance.')
    a=p.parse_args()
    write(a.out,generate(read(a.inputs),a.variant,index(read(a.properties)) if a.properties else None))
