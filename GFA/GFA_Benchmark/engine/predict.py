"""Compare preselected GFA hypotheses. All input and output compositions are at.%."""
import json
import argparse
from pathlib import Path
import numpy as np
import model as m
from scalar import Problem

def _matrix(values):
    x=np.asarray(values,dtype=float)
    if x.ndim!=2 or x.shape[1]!=3 or not len(x) or not np.isfinite(x).all() or x.min()<0 or np.max(abs(x.sum(1)-100))>1e-6:
        raise ValueError('Each composition must have 3 nonnegative finite numbers summing to 100 at.%.')
    return x/100

def predict(name,custom=None):
    if custom is not None:
        r=np.asarray(custom['r_pm'],float)
        h=np.asarray(custom['h12_h13_h23'],float)
        elements=name.split('-')
        if len(set(elements))!=3 or len(elements)!=3 or r.shape!=(3,) or h.shape!=(3,) or not np.isfinite(np.r_[r,h]).all() or min(r)<=0:
            raise ValueError('Specify three different elements, three radii and three equiatomic heats.')
        pairs=['-'.join((elements[i],elements[j])) for i,j in [(0,1),(0,2),(1,2)]]
        conf={'r_pm':dict(zip(elements,r)),'h_kJ_mol':dict(zip(pairs,h))}
        prob=Problem(conf,name)
        H=prob.h
    else:
        if name not in m.syslist:raise ValueError('Use --input for a new system.')
        prob=Problem(m.cfg,name)
        r,H=m.parameters(name)
    if len(set(r))<3:raise ValueError('Tied radii give no unique choice of host in H.')
    A=abs(H)
    K=np.sqrt(A*abs(r[:,None]-r))
    p=[]
    for i in np.argsort(r)[[0,2]]:
        if K[i].sum()<=0:continue
        a=np.linalg.norm(A[i])/A[i].max()
        x=(a*np.eye(3)[i]+K[i]/K[i].sum())/(1+a)
        if x.min()>1.e-8:p.append(x)
    result={'H':np.array(p).reshape(-1,3)}
    messages=[]
    try:
        w=[v for v in prob.sectors(400) if v['mode']=='third']
        P=np.stack([m.parse(v['at']) for v in sorted(w,key=lambda v:v['P'])[:2]])
        result['W']=P
    except (AssertionError,ValueError,FloatingPointError):
        messages.append('W unavailable. A positive and numerically verified solution was not found for all sectors.')
    z=None
    if custom is None:
        z=m.Model(name)
    elif custom.get('phases_at'):
        y=np.unique(np.vstack([np.eye(3),_matrix(custom['phases_at'])]),axis=0)
        if len(y)<=3:raise ValueError('Include at least one compound in phases_at.')
        oldr=m.cfg['r_pm'].copy()
        oldh=m.hmap.copy()
        try:
            m.cfg['r_pm'].update(conf['r_pm'])
            m.hmap.update({frozenset(k.split('-')):v for k,v in conf['h_kJ_mol'].items()})
            z=m.Model(name,custom=([m.fmt(x) for x in y],y))
        finally:
            m.cfg['r_pm']=oldr
            m.hmap=oldh
    else:messages.append('No phases_at supplied. W10, C0 and B unavailable.')
    if z and 'W' in result:
        X=[z.residual(p,.10)[1] for p in result['W']]
        result['W10']=np.array([x for x in X if min(x)>1e-8]).reshape(-1,3)
    return result,z,messages

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    inp=parser.add_mutually_exclusive_group(required=True)
    inp.add_argument('--system',choices=m.syslist)
    inp.add_argument('--input',type=Path,help='JSON file for another system. See example.json.')
    parser.add_argument('--at',action='append',default=[],help='Evaluate a given composition such as 60/25/15. Repeat as needed.')
    opts=parser.parse_args()
    custom=json.loads(opts.input.read_text(encoding='utf-8-sig')) if opts.input else None
    name=custom['system'] if custom is not None else opts.system
    points,z,comments=predict(name,custom)
    print(name,'at.%')
    for k,p in points.items():print(k,' | '.join(m.fmt(x) for x in p) if len(p) else 'no ternary prediction')
    for msg in comments:print(msg)
    if opts.at:
        X=_matrix([v.split('/') for v in opts.at])
        t={'at':list(map(m.fmt,X))}
        for k,p in points.items():
            if len(p):t['d_'+k]=m.dst(X,p)
        if z:
            F=z.costs(X)
            t.update(C0=F.min(1),B=z.B(X),nearest=[z.fs[i] for i in F.argmin(1)])
        print(m.pd.DataFrame(t).round(6).to_string(index=False))
