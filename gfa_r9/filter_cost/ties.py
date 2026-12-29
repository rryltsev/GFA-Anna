"""Enumerate shortlists and final pairs on the nine R9 series, with no outcome-based tie resolution."""
from itertools import combinations
from fractions import Fraction as Q
from collections import defaultdict
from statistics import fmean
from math import isclose,comb,prod

PCTS=(5,10,20,30,50,100)
POLICIES=('uniform','exact','all_boundary','composition_asc','composition_desc')
def check(x,k):
    if not x:raise ValueError(k)
def same(x,y):
    check(isclose(float(x),float(y),abs_tol=1e-11,rel_tol=1e-12),(x,y))

def partition(ids,z,k,tolerance):
    cut=sorted((z[i] for i in ids),reverse=True)[k-1]
    a=tuple(i for i in ids if z[i]>cut+tolerance)
    b=tuple(i for i in ids if abs(z[i]-cut)<=tolerance)
    need=k-len(a)
    check(1<=need<=len(b) and set(a).isdisjoint(b),'boundary')
    return a,b,need

def lists(ids,z,k,policy,coords,first):
    a,b,h=partition(ids,z,k,0. if policy=='exact' else 1e-9)
    if first and policy=='all_boundary':return [a+b]
    if policy.startswith('composition'):
        ordered=sorted(b,key=coords.__getitem__,reverse=policy.endswith('desc'))
        return [a+tuple(ordered[:h])]
    return [a+choice for choice in combinations(b,h)]

def outcomes(ids,z,d,k,policy,coords):
    short=lists(ids,z,k,policy,coords,True)
    selected=defaultdict(Q);pairs=defaultdict(Q)
    for u in short:
        for i in u:selected[i]+=Q(1,len(short))
        choices=lists(u,d,2,policy,coords,False)
        for pair in choices:pairs[tuple(sorted(pair))]+=Q(1,len(short)*len(choices))
    check(sum(pairs.values())==1 and sum(selected.values())==len(short[0]),'probability')
    return selected,pairs,len(short)

def evaluate(root,tab,read):
    lab={r['obs_id']:r for r in read(root/'results/labels.csv')}
    y={i:float(r['low']) for i,r in lab.items()}
    pos={i:tuple(float(r[k]) for k in ('x1','x2','x3')) for i,r in lab.items()}
    predictions=read(root/'results/predictions.csv')
    h,ward=[{r['obs_id']:float(r['score']) for r in predictions if r['variant']=='strict' and r['model_id']==m} for m in ['H','D05_Ward']]
    seeds={(int(r['seed']),r['obs_id']):float(r['score']) for r in read(root/'seeds/ward_predictions.csv') if r['variant']=='strict'}
    check(set(y)==set(h)==set(ward),'strict')
    reference={(int(r['pct']),r['system']):r for r in read(root/'filter/results/by_system.csv') if r['second']=='D05_Ward'}
    systems=sorted({r['system'] for r in lab.values()})
    check(len(systems)==9 and len(reference)==54,'panel')
    for pct in PCTS:
        original={}
        for rep in range(11):
            first=20261301+3*(rep-1)
            d=ward if rep==0 else {i:fmean(seeds[j,i] for j in range(first,first+3)) for i in lab}
            for policy in (POLICIES if rep==0 else ['uniform']):
                group=[];meta=dict(pct=pct,policy=policy,rep=rep)
                distribution={(Q(0),0):Q(1)}
                for s in systems:
                    ids=sorted(i for i in lab if lab[i]['system']==s)
                    check(len({pos[i] for i in ids})==len(ids),s)
                    n=len(ids);k=max(2,(n*pct+99)//100)
                    sel,pairs,count=outcomes(ids,h,d,k,policy,pos)
                    if not rep:
                        check((sel,pairs,count)==outcomes(ids[::-1],h,d,k,policy,pos),'input order')
                    if policy=='uniform' and rep==0:original[s]=sel,pairs
                    initial,initial_pairs=original[s]
                    overlap=sum(min(initial.get(i,0),sel.get(i,0)) for i in ids)
                    k_eff=sum(sel.values())
                    opt=max(y[i] for i in ids)
                    best={pair:max(y[i] for i in pair) for pair in pairs}
                    hit=sum(prob for pair,prob in pairs.items() if best[pair]==opt)
                    attained=sum(best[pair]*prob for pair,prob in pairs.items())
                    # Total variation is the smallest disagreement probability under a coupling.
                    tv=1-sum(min(prob,initial_pairs.get(pair,0)) for pair,prob in pairs.items())
                    row=dict(**meta,system=s,n=n,k=k,retained=int(k_eff),ward_needed=int(k_eff) if k_eff>2 else 0,
                             shortlists=count,pairs=len(pairs),pair_tv=float(tv),outgoing=float(k-overlap),
                             incoming=float(k_eff-overlap),hit2=float(hit),best_mm=attained,
                             worst_mm=min(best.values()),ceiling_mm=max(best.values()))
                    if rep==0 and policy=='uniform':
                        ref=reference[pct,s]
                        same(ref['H_hit2'],hit);same(ref['H_best2_mm'],attained)
                        check(int(ref['k'])==k,(pct,s))
                        check(sum(1 for i in ids if sel.get(i,0)>0)>=k,'shortlist')
                        combined=defaultdict(Q)
                        for (total,successes),mass in distribution.items():
                            for pair,prob in pairs.items():
                                combined[total+Q(str(best[pair])),successes+int(best[pair]==opt)]+=mass*prob
                        distribution=combined
                        for i in ids:
                            final=sum(prob for pair,prob in pairs.items() if i in pair)
                            check(0<=final<=sel.get(i,0)<=1,i)
                            tab['membership'].append(dict(pct=pct,system=s,obs_id=i,p_kept=float(sel.get(i,0)),p_pair=float(final)))
                    group.append(row)
                    tab['outcomes'].append(row)
                if policy=='uniform' and rep==0:
                    check(sum(distribution.values())==1,pct)
                    same(sum(a*w for (a,b),w in distribution.items())/len(systems),fmean(r['best_mm'] for r in group))
                    same(sum(b*w for (a,b),w in distribution.items())/len(systems),fmean(r['hit2'] for r in group))
                    for (a,b),mass in sorted(distribution.items()):
                        tab['distribution'].append(dict(pct=pct,best_mm=float(a/len(systems)),hits=b,probability=float(mass),
                                                      numerator=mass.numerator,denominator=mass.denominator))
                tab['sensitivity'].append(dict(**meta,retained=sum(r['retained'] for r in group),
                    ward_needed=sum(r['ward_needed'] for r in group),ambiguous=sum(r['shortlists']>1 for r in group),
                    multiple_pairs=sum(r['pairs']>1 for r in group),pair_changed=sum(r['pair_tv']>1e-12 for r in group),
                    possible_panels=prod(r['shortlists'] for r in group),
                    **{k:fmean(r[k] for r in group) for k in ('hit2','best_mm','pair_tv','worst_mm','ceiling_mm')}))
    for pct in PCTS:
        vals=[r for r in tab['sensitivity'] if r['pct']==pct and r['policy']=='uniform']
        for k in ('hit2','best_mm','pair_tv','pair_changed'):
            x=[r[k] for r in vals[1:]]
            check(len(x)==10,'seed triples')
            tab['states'].append(dict(pct=pct,metric=k,original=vals[0][k],mean=fmean(x),minimum=min(x),maximum=max(x)))
