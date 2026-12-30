"""Portable preflight. Only inputs in engine/data are from the development set.
The external panel calls predict with chemistry and no observations or phase list.
"""
import os,sys,json,re,itertools,hashlib,warnings
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
from itertools import combinations,permutations
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'engine'))
from predict import predict
import model as m
from scalar import Problem
out=here/'outputs'
props=json.loads((here/'inputs/pilot_properties.json').read_text())
R=props['r_pm']
M={frozenset(p.split('-')):v for p,v in props['h_kJ_mol'].items()}
def key(s): return '-'.join(sorted(s.split('-')))
D9={key(s) for s in m.syslist}
seen=D9|{key(s) for s in ('Y-Cu-Mg','La-Co-Al','La-Ni-Al','La-Cu-Al','Au-Cu-Si')}
hipt=('Co-Fe-Zr','Co-Ti-Zr','Co-V-Zr','Fe-Ti-Nb')
def custom(s):
    e=s.split('-')
    return dict(system=s,r_pm=[R[a] for a in e],h12_h13_h23=[M[frozenset(pair)] for pair in combinations(e,2)])
def interval(y):
    q=re.fullmatch(r'(<=|>=|<|>)?(\d+(?:\.\d+)?)',str(y))
    if q is None:raise ValueError(y)
    op,x=q.groups()
    x=float(x)
    return {None:(x,x,False,False),'<':(-np.inf,x,True,True),'<=':(-np.inf,x,True,False),
        '>':(x,np.inf,True,True),'>=':(x,np.inf,False,True)}[op]
def less(a,b):return a[1]<b[0] or (a[1]==b[0] and (a[3] or b[2]))
def replay():
    ref=pd.read_csv(here/'reference/shortlist.csv')
    order_check=[]
    for s in m.syslist:
        pts,_,_=predict(s)
        for k in ['W','W10','H']:
            saved=m.xs(ref[(ref.system==s)&(ref.method==k)&(ref.interior==1)])
            assert np.allclose(pts[k],saved,rtol=0,atol=2.e-8),(s,k)
        for series,g in m.obs[m.obs.system==s].groupby('series'):
            x=m.xs(g)
            t=list(map(interval,g.D))
            ij=[(i,j) for i,j in permutations(range(len(t)),2) if less(t[i],t[j])]
            l,r=np.array(ij).T
            leaders=[i for i in range(len(t)) if i not in l]
            for k,P in pts.items():
                if len(P)==0:continue
                d=m.dst(x,P)
                diff=d[l]-d[r]
                good=float((diff>1.e-9).sum()+.5*(abs(diff)<=1.e-9).sum())
                order_check.append(dict(system=s,series=series,method=k,pairs=len(ij),n=len(g),
                   C=good/len(ij),d=min(d[leaders]),hit=min(d[leaders])<=5+1e-7))
    t=pd.DataFrame(order_check)
    a=t.groupby(['method','system'])[['C','d']].mean().groupby(level=0).mean()
    a=a.join(t.groupby('method')[['pairs','n','hit']].sum())
    b=pd.read_csv(here/'reference/comparison.csv').query("subset=='all'").set_index('method')
    assert np.allclose(a[['C','d']],b.loc[a.index,['C','d']],atol=1.e-6,rtol=0)
    assert (a.pairs==1033).all() and (a.hit==10).all() and (a.n==141).all()
    t.to_csv(out/'replay_series.csv',index=False)
    a.to_csv(out/'replay_summary.csv')
    print(a.to_string())
def plans(s):
    q=custom(s)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        points,_,_=predict(s,q)
    j={'system':s,'seen':key(s) in seen,'H_n':len(points['H']),'W_n':len(points.get('W',[])),
       'warnings':len(ws)}
    for mth in ['W','H']:
        for branch in range(2):
            j[mth+str(branch+1)]=m.fmt(points[mth][branch]) if branch<j[mth+'_n'] else ''
    j['H_status']={2:'two',1:'one_interior',0:'none'}[j['H_n']]
    j['W_status']='two' if j['W_n']==2 else ('no_exothermic_pair' if min(q['h12_h13_h23'])>=0 else 'legacy_sector_failure')
    return j,points
def tables():
    a=pd.read_csv(here/'inputs/schultz_table5_counts.csv')
    assert len(a)==83 and a.n.sum()==177 and a.system.map(key).nunique()==83
    a['arity']=a.system.str.count('-')+1
    a['seen']=a.system.map(key).isin(seen)
    t=a[a.arity==3]
    rows=[]
    cfg=json.loads((here/'protocol.json').read_text(encoding='utf8'))
    assert {key(s) for s in cfg['development']+cfg['previously_inspected']}==seen
    held=t[~t.seen & ~t.system.map(key).isin({key(s) for s in cfg['pilot_exclude']})]
    assert len(held[held.n>=2])==4 and held[held.n>=2].n.sum()==17
    assert held[held.n>=5].system.map(key).tolist()==['Cu-Ti-Zr']
    for name,g in [('all',a),('ternaries',t),('new_ternaries',t[~t.seen]),('post_pilot_ternaries',held)]:
        for n in [1,2,3,5]:
            b=g[g.n>=n]
            rows.append(dict(subset=name,min_n=n,systems=len(b),records=b.n.sum(),
                        max_pairs=sum(k*(k-1)//2 for k in b.n)))
    d=pd.DataFrame(rows)
    print(d.to_string(index=False));d.to_csv(out/'Rc_inventory.csv',index=False)
    core=t[(~t.seen)&(t.n>=2)]
    assert len(core)==6 and sum(core.n)==28
    rows=[]
    for s in [*hipt,*core.system]:
        j,p=plans(s)
        j['target']='AM_sputter' if s in hipt else 'Rc'
        j['n_S5']=int(core.loc[core.system==s,'n'].iloc[0]) if s not in hipt else ''
        rows.append(j)
        # Compare unordered sets of centres upon all permutations.
        for perm in permutations(range(3)):
            other='-'.join([s.split('-')[i] for i in perm])
            _,q=plans(other)
            for k in ['W','H']:
                assert (k in p)==(k in q) and len(p.get(k,[]))==len(q.get(k,[])),(s,other,k)
                if len(p.get(k,[])):
                    assert max(m.dst(p[k],q[k][:,np.argsort(perm)]))<1.e-5,(s,other,k)
    b=pd.DataFrame(rows)
    b.to_csv(out/'external_centres.csv',index=False)
    print(b.to_string(index=False))
def panel():
    g=pd.DataFrame([plans('-'.join(e))[0] for e in combinations(props['panel'],3)])
    g.to_csv(out/'chemistry_panel.csv',index=False)
    assert len(g)==120 and (g.W_n==2).sum()==106 and (g.H_n==2).sum()==104
    assert ((g.W_n==2)&(g.H_n==2)).sum()==92 and (g.H_n==1).sum()==15
    print(g.groupby(['seen','W_status','H_status']).size())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    out.mkdir(exist_ok=True)
    assert all(R[a]==v for a,v in m.cfg['r_pm'].items())
    assert all(v==m.hmap[p] for p,v in M.items() if p in m.hmap)
    assert less(interval('<5'),interval(5)) and not less(interval('<5'),interval(4))
    assert not less(interval('<=5'),interval(5)) and less(interval(5),interval('>5'))
    replay();tables();panel()
