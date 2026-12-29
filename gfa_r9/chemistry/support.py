"""Composition support from normalized keys. No diameter values are used to measure distances."""
from collections import Counter,defaultdict
from math import fsum,isclose
from fractions import Fraction
from itertools import combinations
from functools import lru_cache
import csv,hashlib

POOLS=('diameter','pruned','conditional','positive')
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def check(x,k):
    if not x:raise ValueError(k)
def same(x,y):
    if x is None or y is None or x=='' or y=='':
        check(x in ('',None) and y in ('',None),(x,y));return
    check(isclose(float(x),float(y),abs_tol=1e-11,rel_tol=1e-11),(x,y))
def digest(train):
    text='\n'.join(f"{r['obs_id']}|{float(r['low']):.17g}" for r in train)
    return hashlib.sha256(text.encode()).hexdigest()

@lru_cache(None)
def comp(key):
    name,*values=key.split('|')
    elements=name.split('-')
    fractions=list(map(Fraction,values))
    check(len(set(elements))==len(elements)==len(values) and min(fractions)>0 and sum(fractions)==1,'composition')
    return dict(zip(elements,map(float,fractions)))

def validate(rows):
    ids=set()
    for r in rows:
        x=comp(r['key'])
        check(r['system']=='-'.join(x) and r['obs_id'] not in ids,'composition keys')
        ids.add(r['obs_id'])
        if 'x1' in r:
            for j,value in enumerate(x.values(),1):same(value,r[f'x{j}'])

def select(pool,rows,s):
    test=set(s.split('-'))
    if pool=='diameter':return list(rows)
    if pool=='pruned':return [r for r in rows if len(test.intersection(comp(r['key'])))<2]
    if pool in ('conditional','positive'):
        cut=1 if pool=='conditional' else 5
        return [r for r in rows if float(r['low'])>=cut]
    raise ValueError(pool)

def profile(v,pool,s,lab,train):
    ids=[r for r in lab if r['system']==s]
    for k in ('source_group','obs_id','key','system'):
        check(not {r[k] for r in ids}&{r[k] for r in train},(v,pool,s,k))
    elems=s.split('-')
    ex=[comp(r['key']) for r in train]
    check(all(not set(elems)<=x.keys() for x in ex),('superset',v,pool,s))
    meta=dict(variant=v,pool=pool,system=s)
    count={}
    support=[]
    for terms in [*( (e,) for e in elems),*combinations(elems,2)]:
        found=[r for r,x in zip(train,ex) if all(e in x for e in terms)]
        sources=len({r['source_group'] for r in found})
        count['-'.join(terms)]=sources
        support.append(dict(**meta,term='-'.join(terms),order=len(terms),n_rows=len(found),
                            n_systems=len({r['system'] for r in found}),n_sources=sources))
    pairs=[r['term'] for r in support if r['order']==2 and r['n_rows']]
    absent=[e for e in elems if not count[e]]
    single=[e for e in elems if count[e]==1]
    detail=dict(**meta,n_train=len(train),n_systems=len({r['system'] for r in train}),
                n_sources=len({r['source_group'] for r in train}),n_absent=len(absent),absent=' '.join(absent),
                single_source=' '.join(single),n_pairs=len(pairs),pairs=' '.join(pairs))
    points=[]
    for row in ids:
        x=comp(row['key'])
        # Group minima by training source before taking the second distance.
        sources={};near=2.;winner=None
        for r,z in zip(train,ex):
            dist=1.-fsum(min(vv,z.get(e,0.)) for e,vv in x.items())
            src=r['source_group']
            sources[src]=min(dist,sources.get(src,2.))
            if dist<near:near=dist;winner=z
        same(near,.5*fsum(abs(x.get(e,0)-winner.get(e,0)) for e in set(x)|set(winner)))
        sorted_d=sorted(sources.values())
        missing=fsum(x[e] for e in absent)
        check(missing<=near+1e-12 and 0<near<=1.,(v,pool,s,near))
        points.append(dict(**meta,obs_id=row['obs_id'],absent_fraction=missing,
                           single_fraction=fsum(x[e] for e in single),nearest=near,
                           next_source=sorted_d[1] if len(sorted_d)>1 else None,
                           nearest_sources=sum(abs(z-near)<1e-12 for z in sorted_d)))
    return detail,support,points

def select_pool(m):
    if m in ('gamma3','gamma3_clip'):return 'no_fit'
    if m=='M09_RF16_pruned':return 'pruned'
    if m in ('Z22_CNN','Z22_clip','X21_C'):return 'conditional'
    if m=='X21_R':return 'positive'
    return 'diameter'
