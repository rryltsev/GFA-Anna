"""Independent check for a set of *complete* series. One prediction per sample.
CSV UTF-8. Python 3.10+. Absolute tolerance applies to raw score; set from source.
"""
from pathlib import Path
from collections import defaultdict
from statistics import fmean
from itertools import combinations
import argparse,csv,json,math
ROOT=Path(__file__).resolve().parent

def read(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f)
        if len(set(r.fieldnames or []))!=len(r.fieldnames or []): raise ValueError('duplicate column')
        return list(r)

def write(path,rows):
    rows=list(rows)
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def index(rows):
    d={}
    for r in rows:
        key=r['obs_id']
        if not key.strip() or key in d: raise ValueError('missing or duplicate obs_id')
        d[key]=r
    if not d: raise ValueError('empty input')
    return d

def metric(y,s,mm=None,tol=0.0):
    if len(y)!=len(s) or len(y)<2 or (mm is not None and len(mm)!=len(y)):
        raise ValueError('invalid length')
    if not math.isfinite(tol) or tol<0 or not all(math.isfinite(v) for v in [*y,*s,*(mm or [])]) or min(y)<=0:
        raise ValueError('invalid y, score, mm or tolerance')
    points2=0
    ties=pairs=0
    for i,j in combinations(range(len(y)),2):
        if y[i]==y[j]: continue
        pairs+=1
        if abs(s[i]-s[j])<=tol:
            ties+=1
            points2+=1
        else:
            points2+=2*int((s[i]>s[j])==(y[i]>y[j]))
    if not pairs: raise ValueError('all targets equal')
    # Average uniformly over all possible selections at the second position.
    cut=sorted(s,reverse=True)[1]
    sure=[i for i,a in enumerate(s) if a>cut+tol]
    boundary=[i for i,a in enumerate(s) if abs(a-cut)<=tol]
    best=[max(y[j] for j in sure+list(pick)) for pick in combinations(boundary,2-len(sure))]
    v=max(y)
    out=dict(n=len(y),pairs=pairs,leaders=y.count(v),points2=points2,ties=ties,C=points2/(2*pairs),
             hit2=best.count(v)/len(best),regret2_mm=fmean(v-b for b in best),best2_mm=fmean(best))
    if mm is not None:out['MAE_mm']=fmean(abs(k-a) for a,k in zip(y,mm))
    return out

def score(labels,pred,tol=0.0):
    obs=index(labels)
    scores=index(pred)
    if obs.keys()!=scores.keys():raise ValueError('ID mismatch. Supply exactly the same complete series')
    groups=defaultdict(list)
    for k,row in obs.items():
        groups[row['system'],row['series']].append(k)
    table=[]
    allmm=[scores[i].get('pred_mm','') not in ('',None) for i in obs]
    if any(allmm)!=all(allmm):raise ValueError('partial mm predictions')
    for (sys,ser),ids in sorted(groups.items()):
        if len({obs[i]['source_group'] for i in ids})!=1:raise ValueError('mixed sources')
        y=[float(obs[i]['dmax_mm']) for i in ids]
        s=[float(scores[i]['score']) for i in ids]
        mm=[float(scores[i]['pred_mm']) for i in ids] if all(allmm) else None
        m=metric(y,s,mm,tol)
        if len(ids)<5 or m['pairs']<3:raise ValueError('series outside R9 design')
        table.append(dict(system=sys,series=ser,source_group=obs[ids[0]]['source_group'],**m))
    stats=dict(systems=len({r['system'] for r in table}),series=len(table),
               sources=len({r['source_group'] for r in table}),n=len(obs),pairs=sum(r['pairs'] for r in table))
    for col in ['C','hit2','regret2_mm','best2_mm']+(['MAE_mm'] if all(allmm) else []):
        tmp=defaultdict(list)
        for row in table: tmp[row['system']].append(row[col])
        stats[col]=fmean(fmean(a) for a in tmp.values())
    return stats,table

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('predictions')
    a.add_argument('--labels',default=ROOT/'data/r9_report.csv')
    a.add_argument('--tol',type=float,default=0.)
    a.add_argument('--out')
    args=a.parse_args()
    result,table=score(read(args.labels),read(args.predictions),args.tol)
    if args.out: write(args.out,table)
    print(json.dumps(result,indent=2))
