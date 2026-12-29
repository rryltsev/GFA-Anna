"""R9 two-stage retrospective evaluation. All expectations are finite sums."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import io
from itertools import combinations, product
import json
import math
from math import comb
from pathlib import Path


PCTS=(5,10,20,30,50,100)
FIRST=('H','Random','W','negP','PHS','PHS_Gallego','PHSS_Gallego','B_delta_Hmix')
SECOND=('D05_Ward','D05_plain','RF','M10_RF','M11_NN','M11_XGB','Z22_CNN','Z23_DNN','inner_selected')
ZERO={'gamma1','gamma2','gamma3','gamma3_clip','entropy'}
ARCHIVE=('loss_leader1','loss_leader2_extra','loss_good1','loss_good2_extra','hit2','best2_mm','regret2_mm')
METRICS=ARCHIVE+('best1_mm','loss1_mm','loss2_mm','hit1','hit5_2')
EPS=1e-9
ATOL=1e-10


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def encode(rows):
    buf=io.StringIO(newline='')
    fmt=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator='\n')
    fmt.writeheader()
    for row in rows:
        fmt.writerow({k:format(float(v),'.16g') if isinstance(v,F) else v for k,v in row.items()})
    return buf.getvalue().encode('utf-8-sig')


def mean(values):
    values=[v for v in values if v is not None]
    return sum(values,F(0))/len(values) if values else None


def top(score,k,tol):
    cut=sorted(score,reverse=True)[k-1]
    a=tuple(i for i,v in enumerate(score) if v>cut+tol)
    b=tuple(i for i,v in enumerate(score) if abs(v-cut)<=tol)
    h=k-len(a)
    assert 0<h<=len(b) and set(a).isdisjoint(b)
    return a,b,h


@lru_cache(None)
def retained(y,a,b,h):
    """Distribution of the largest measured value surviving stage 1."""
    prior=0
    ways=comb(len(b),h)
    lo=max((y[i] for i in a),default=F(0))
    mass={}
    for t in sorted(set(y)):
        n=comb(sum(y[i]<=t for i in b),h) if t>=lo else 0
        mass[t]=F(n-prior,ways)
        prior=n
    assert prior==ways and min(mass.values())>=0
    return dict(hit1=mass[max(y)],loss_leader1=1-mass[max(y)],
                loss_good1=sum((p for t,p in mass.items() if t<5),F(0)) if max(y)>=5 else None,
                best1_mm=sum(t*p for t,p in mass.items()))


@lru_cache(None)
def groups(score,tol):
    """Reject a non-transitive tie chain instead of silently changing its meaning."""
    values=sorted(set(score))
    rank={}
    for i,z in enumerate(values):
        rank[z]=0 if i==0 else rank[values[i-1]]+int(z-values[i-1]>tol)
    for x,y in combinations(values,2):
        assert (rank[x]==rank[y])==(abs(x-y)<=tol), 'Non-transitive scores'
    return tuple(rank[v] for v in score)


@lru_cache(None)
def pair_weights(a,b,h,ranks):
    """Count each final pair by first-stage draws that can yield the pair."""
    # Absorb a fully retained first-stage boundary into the fixed set.
    if h==len(b):
        a,b,h=a+b,(),0
    total=comb(len(b),h)
    out={}
    for i,j in combinations(a+b,2):
        c=min(ranks[i],ranks[j])
        if any(ranks[x]>c for x in a if x!=i and x!=j):
            continue
        rem=h-int(i in b)-int(j in b)
        if rem<0:
            continue
        # The pair must be retained, with no other higher-scoring candidate.
        # Unfixed places in B can only be tied with its weaker member or below.
        low=sum(ranks[x]<c for x in b)
        ties=sum(ranks[x]==c for x in b if x!=i and x!=j)
        tied_in_pair=1+int(ranks[i]==ranks[j])
        base=tied_in_pair+sum(ranks[x]==c for x in a if x!=i and x!=j)
        prob=sum((F(comb(ties,t)*comb(low,rem-t),total*comb(base+t,tied_in_pair))
                  for t in range(max(0,rem-low),min(ties,rem)+1)),F(0))
        if prob:
            out[i,j]=prob
    assert sum(out.values())==1
    return out


@lru_cache(None)
def evaluate(y,score1,score2,k,tol1,tol2):
    a,b,h=top(score1,k,tol1)
    res=retained(y,a,b,h).copy()
    weights=pair_weights(a,b,h,groups(score2,tol2))
    D=max(y)
    mass=defaultdict(F)
    for (i,j),p in weights.items():
        mass[max(y[i],y[j])]+=p
    hit=mass[D]
    best=sum(t*p for t,p in mass.items())
    good=sum((p for t,p in mass.items() if t>=5),F(0)) if D>=5 else None
    res.update(loss_leader2_extra=res['hit1']-hit,
               loss_good2_extra=1-good-res['loss_good1'] if D>=5 else None,
               hit2=hit,best2_mm=best,regret2_mm=D-best,hit5_2=good,
               loss1_mm=D-res['best1_mm'],loss2_mm=res['best1_mm']-best)
    assert all(v is None or v>=0 for v in res.values())
    assert res['loss1_mm']+res['loss2_mm']==res['regret2_mm']
    assert res['loss_leader1']+res['loss_leader2_extra']+hit==1
    if k==2:
        assert best==res['best1_mm'] and hit==res['hit1']
    if k==len(y):
        assert res['hit1']==1 and res['loss1_mm']==0
    return dict(**res,n_boundary=len(b),boundary_slots=h)


def compare(error,section,row,field,value):
    raw=row[field]
    if value is None:
        assert not raw
    else:
        e=abs(float(value)-float(raw))
        assert e<=ATOL,(section,field,value,raw,e)
        error[section]=max(error[section],e)


def toll(model):
    return 0. if model in ZERO else EPS


def run(src,more,out):
    assert out.resolve() not in {src.resolve(),more.parent.resolve()}
    files={k:src/(k+'.csv') for k in ('labels','predictions','funnel','funnel_summary','summary')}
    labs=read(files['labels'])
    ids=defaultdict(list)
    y=defaultdict(dict)
    source={}
    series={}
    origin={}
    assert len(labs)==len({r['obs_id'] for r in labs})==len({r['key'] for r in labs})
    for r in labs:
        s,i=r['system'],r['obs_id']
        assert r['units']=='mm' and r['target']=='Dmax_mm'
        assert F(r['low'])==F(r['high'])>0 and not int(r['open_low']) and not int(r['open_high'])
        assert source.setdefault(s,r['source_group'])==r['source_group']
        assert series.setdefault(s,r['series_id'])==r['series_id']
        ids[s].append(i)
        y[s][i]=F(r['low'])
        origin[i]=s
    systems=sorted(ids)
    for s in systems:
        ids[s].sort()
        y[s]=tuple(y[s][i] for i in ids[s])
        assert len(y[s])>=2
    matrix=defaultdict(dict)
    for path,extra in [(files['predictions'],False),(more,True)]:
        for row in read(path):
            model=row['model_id']
            if row['variant']!='strict' or (extra and model!='DU22_Magpie'):
                continue
            i=row['obs_id']
            s=origin[i]
            assert row['system']==s and row['series']==series[s] and row['source_group']==source[s]
            assert i not in matrix[model]
            val=float(row['score']) if row['score'] else None
            assert (val is not None and math.isfinite(val))==(row['status']=='ok')
            matrix[model][i]=val
    scores={}
    for name,vals in matrix.items():
        assert set(vals)==set(origin)
        for s in systems:
            z=tuple(vals[i] for i in ids[s])
            if None not in z:
                scores[name,s]=z
    for s in systems:
        assert len(set(scores['Random',s]))==1
    error=defaultdict(float)
    active={}
    partial=set()
    seen=set()
    inner={}
    for row in read(files['funnel']):
        s=row['system']
        f,m,sel=row['filter'],row['second'],row['selected_model']
        assert row['series']==series[s] and row['source_group']==source[s]
        if m=='inner_selected':
            assert inner.setdefault(s,sel)==sel
        else:
            assert sel==(f if m=='direct' else m)
        q=round(float(row['q'])*100)
        assert q in PCTS and abs(q/100-float(row['q']))<1e-12
        key=(s,f,m,q)
        assert key not in seen
        seen.add(key)
        v=y[s]
        n=len(v)
        k=max(2,(n*q+99)//100)
        assert (n,k,v.count(max(v)),sum(x>=5 for x in v))==tuple(int(row[c]) for c in ['n','kept','n_leaders','n_good'])
        compare(error,'funnel',row,'fraction',F(k,n))
        if (f,s) not in scores or (sel,s) not in scores:
            assert row['status']=='incomplete_series'
            partial.add(key)
            continue
        assert row['status']=='ok' and float(row['mc_se'])==0
        r=evaluate(v,scores[f,s],scores[sel,s],k,toll(f),toll(sel))
        for field in ARCHIVE+('n_boundary','boundary_slots'):
            compare(error,'funnel',row,field,r[field])
        active[key]=dict(**r,kept=k,fraction=F(k,n))
    assert set(inner)==set(systems)
    assert set(product(systems,FIRST,SECOND,PCTS))<=set(active)
    direct={}
    for row in read(files['summary']):
        if row['variant']!='strict':
            continue
        name=row['model_id']
        entries=[active[s,name,'direct',100] for s in systems if (name,s) in scores]
        assert len(entries)==int(row['systems'])
        for key,col in [('hit2','hit2'),('best2_mm','best2'),('regret2_mm','regret2')]:
            compare(error,'summary',row,col,mean(t[key] for t in entries))
        direct[name]=len(entries)
    summaries={}
    for row in read(files['funnel_summary']):
        f,m,q=row['filter'],row['second'],round(float(row['q'])*100)
        values=[active[s,f,m,q] for s in systems if (s,f,m,q) in active]
        assert len(values)==int(row['systems'])
        r={name:mean(t[name] for t in values) for name in METRICS+('fraction',)}
        for field in ARCHIVE+('fraction',):
            compare(error,'funnel_summary',row,field,r[field])
        assert (f,m,q) not in summaries
        summaries[f,m,q]=r
    assert set(summaries)=={(f,m,q) for s,f,m,q in active}
    # The archived 'direct' control is the same ranking on both stages.
    # Its final pair must equal direct ranking of the full list.
    for (s,f,m,q),r in active.items():
        if m=='direct':
            base=active[s,f,m,100]
        elif q==100:
            base=active[s,'Random',m,100]
        else:
            continue
        assert all(r[c]==base[c] for c in ('hit2','best2_mm','regret2_mm','hit5_2'))
    controls=[]
    for name in FIRST+SECOND:
        is_first=name in FIRST
        ref=summaries[(name,'direct',100) if is_first else ('Random',name,100)]
        controls.append(dict(method=name,stage='filter' if is_first else 'second',
                             evaluations=0 if is_first else len(labs),melts=2*len(systems),
                             **{c:ref[c] for c in ('hit2','best2_mm','regret2_mm','hit5_2')}))
    costs=[]
    stages=[]
    filters=[]
    paired=[]
    system_rows=[]
    good_count=sum(max(y[s])>=5 for s in systems)
    for q in PCTS:
        kept=[active[s,'H','direct',q]['kept'] for s in systems]
        n=sum(kept)
        cost=dict(pct=q,evaluations=n,melts=2*len(systems))
        costs.append(dict(**cost,points=len(labs),ratio=F(n,len(labs)),
                          mean_fraction=summaries['H','direct',q]['fraction'],
                          fixed_pairs=kept.count(2),**dict(zip(systems,kept))))
        for f in FIRST:
            for s in systems:
                r=active[s,f,'direct',q]
                stages.append(dict(pct=q,filter=f,system=s,n=len(y[s]),k=r['kept'],
                                   optimum_mm=max(y[s]),leaders=y[s].count(max(y[s])),
                                   good=sum(x>=5 for x in y[s]),
                                   **{k:r[k] for k in ('n_boundary','boundary_slots','hit1','loss_leader1',
                                                     'loss_good1','best1_mm','loss1_mm')}))
        for f,m in list(product(FIRST,SECOND))+[('D05_GFA','D05_Ward')]:
            assert all((s,f,m,q) in active for s in systems)
            r=summaries[f,m,q]
            filters.append(dict(**cost,filter=f,second=m,systems=len(systems),systems_ge5=good_count,
                                **{c:r[c] for c in ('hit1','hit2','best1_mm','best2_mm','regret2_mm',
                                             'loss1_mm','loss2_mm','loss_leader1','loss_leader2_extra',
                                             'loss_good1','loss_good2_extra','hit5_2')}))
        for m in SECOND:
            H,U,D=(summaries[f,m,p] for f,p in [('H',q),('Random',q),('Random',100)])
            row=dict(**cost,second=m)
            for tag,r in [('H',H),('random',U),('direct_full',D)]:
                for key in ['hit2','best2_mm','hit5_2']:
                    row[tag+'_'+key]=r[key]
            effects=[]
            for s in systems:
                h,u,d=(active[s,f,m,p] for f,p in [('H',q),('Random',q),('Random',100)])
                rec=dict(pct=q,system=s,second=m,model=inner[s] if m=='inner_selected' else m,
                         n=len(y[s]),k=h['kept'],optimum_mm=max(y[s]))
                for tag,r in [('H',h),('random',u),('direct_full',d)]:
                    fields=['hit2','best2_mm']
                    if tag!='direct_full':
                        fields+=['loss_leader1','loss_leader2_extra','loss1_mm','loss2_mm','loss_good1','loss_good2_extra']
                    for key in fields:
                        rec[tag+'_'+key]=r[key]
                for key in ['hit2','best2_mm']:
                    rec['delta_'+key]=h[key]-u[key]
                system_rows.append(rec)
                effects.append(rec)
            for key in ['hit2','best2_mm']:
                row['delta_'+key]=H[key]-U[key]
                row['vs_full_'+key]=H[key]-D[key]
                row['vs_H_only_'+key]=H[key]-summaries['H','direct',100][key]
                vals=[t['delta_'+key] for t in effects]
                assert row['delta_'+key]==mean(vals)
                row['wins_'+key]=sum(v>0 for v in vals)
                row['ties_'+key]=sum(v==0 for v in vals)
                row['losses_'+key]=sum(v<0 for v in vals)
            paired.append(row)
    results={'costs.csv':costs,'direct.csv':controls,'filters.csv':filters,'stages.csv':stages,
            'paired.csv':paired,'by_system.csv':system_rows}
    output={k:encode(v) for k,v in results.items()}
    report=dict(sha256_input={name+'.csv':digest(path) for name,path in files.items()},
                all_rounds_sha256=digest(more),output={k:sha256(v).hexdigest() for k,v in output.items()},
                systems=len(systems),sources=len(set(source.values())),points=len(labs),
                threshold_systems=good_count,inner_selected=inner,strict_summary_rows=len(direct),
                verified_funnel_rows=len(active),verified_funnel_summary_rows=len(summaries),
                skipped_incomplete=len(partial),incomplete_filters=sorted({f for s,f,m,q in partial}),
                max_abs_errors=error,archive_atol=ATOL,tie_absolute=EPS,
                rows={k:len(rows) for k,rows in results.items()})
    out.mkdir(parents=True,exist_ok=True)
    for name,content in output.items():
        (out/name).write_bytes(content)
    (out/'checks.json').write_bytes((json.dumps(report,sort_keys=True,indent=2)+'\n').encode())
    print('PASS',len(active),len(partial),len(summaries),dict(error),report['rows'])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--all-rounds',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    run(args.input,args.all_rounds or args.input.parent/'all_rounds'/'predictions.csv',args.out)
