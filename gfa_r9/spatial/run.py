"""Spatial H2 reanalysis for the R9 panel, using only Python 3.10+ standard library."""
from pathlib import Path
from collections import defaultdict
from bisect import bisect_left
from itertools import combinations,product,combinations_with_replacement,groupby
from functools import lru_cache
from statistics import fmean
import math,csv,argparse,io

HERE=Path(__file__).resolve().parent
Q=(.05,.10,.20,.30,.50,1.)
T=(2,5,10)
N=(10000,40000,160000)
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as s:return list(csv.DictReader(s))
def check(ok,context):
    if not ok:raise ValueError(context)
def same(x,z,context):
    check((z is None and x in ('',None)) or
          (z is not None and x not in ('',None) and math.isclose(float(x),float(z),abs_tol=2e-10,rel_tol=2e-12)),(context,x,z))
def mean(values):
    a=[v for v in values if v is not None]
    return fmean(a) if a else None
def make_csv(path,rows,verify):
    buf=io.StringIO()
    out=csv.DictWriter(buf,rows[0].keys(),lineterminator='\n')
    out.writeheader()
    for r in rows:
        out.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})
    if verify:check(buf.getvalue().encode()==path.read_bytes(),path)
    else:path.write_bytes(buf.getvalue().encode())
def xyz(r):return tuple(float(r[k]) for k in ('x1','x2','x3'))
def eps(m):return 0 if m in ('gamma1','gamma2','gamma3','gamma3_clip','entropy') else 1e-9
def classify(score,cut,w,e):
    return [1. if p>cut+e else 0. if p<cut-e else w for p in score]
def list_rule(scores,q,e):
    b=len(scores)*q
    cut=sorted(scores,reverse=True)[math.ceil(b)-1] if q<1 else -math.inf
    gt=sum(x>cut+e for x in scores)
    ties=sum(cut-e<=x<=cut+e for x in scores)
    w=(b-gt)/ties if ties else 1.
    a=classify(scores,cut,w,e)
    same(sum(a),b,'list budget')
    return cut,w,a

def measures(y,pr,t):
    pos=[a for a,b in zip(pr,y) if b>=t]
    neg=[a for a,b in zip(pr,y) if b<t]
    u=fmean(pr)
    r,f=mean(pos),mean(neg)
    mix=bool(pos and neg)
    return dict(n=len(y),good=len(pos),U=u,R=r,F=f,R_minus_U=r-u if mix else None,
                R_minus_F=r-f if mix else None)

def aggregate(rows,q):
    pos=[r for r in rows if r['good']]
    mix=[r for r in pos if r['good']<r['n']]
    total=sum(r['good'] for r in rows)
    expected=sum(r['good']*r['R'] for r in pos)
    rec=mean(r['R'] for r in pos)
    return dict(systems=len(rows),positive=len(pos),mixed=len(mix),good=total,
                expected_hits=expected,pooled_R=expected/total if total else None,
                macro_R=rec,U_positive=mean(r['U'] for r in pos),
                R_minus_q=rec-q if pos and q is not None else None,
                R_mixed=mean(r['R'] for r in mix),U_mixed=mean(r['U'] for r in mix),
                F_mixed=mean(r['F'] for r in mix),
                gain=mean(r['R_minus_U'] for r in mix),gap=mean(r['R_minus_F'] for r in mix),
                U_all=mean(r['U'] for r in rows))

def area_boxes(centers,r):
    # Inclusion-exclusion for a simplex clipped by lower and upper bounds.
    # After translation, triangle area scales with the square of remaining mass.
    lo=[max(0,max(c[j]-r for c in centers)) for j in range(3)]
    hi=[min(1,min(c[j]+r for c in centers)) for j in range(3)]
    if any(a>=b for a,b in zip(lo,hi)):return 0.
    terms=[]
    for bits in product((0,1),repeat=3):
        rem=1-sum((hi if b else lo)[j] for j,b in enumerate(bits))
        terms.append((-1)**sum(bits)*max(0.,rem)**2)
    return math.fsum(terms)
def union(cs,d):
    a=area_boxes(cs[:1],d)
    b=area_boxes(cs[1:],d)
    joint=area_boxes(cs,d)
    return a,b,joint,a+b-joint
def continuous(cs,q):
    a,b=0.,1.
    if q==1:return 1.
    for _ in range(65):
        r=(a+b)/2
        if union(cs,r)[-1]>=q:b=r
        else:a=r
    same(union(cs,b)[-1],q,'continuous budget')
    return b

def exact_null(groups):
    # All permutations of the labels conditional on each system's number of positives.
    cond=[]
    obs=0.
    for y,p in groups:
        n=sum(t>=5 for t in y)
        cond.append(sorted(fmean(sub) for sub in combinations(p,n)))
        obs+=fmean(a for t,a in zip(y,p) if t>=5)
    a,b=cond
    ways=len(a)*len(b)
    events=sum(len(b)-bisect_left(b,obs-x-2e-12) for x in a)
    same((fmean(a)+fmean(b))/2,mean(fmean(p) for y,p in groups),'random null')
    return ways,events,events/ways

@lru_cache(None)
def draws(n):
    cases=[]
    for sample in combinations_with_replacement(range(n),n):
        mass=math.factorial(n)
        for _,group in groupby(sample):mass//=math.factorial(len(list(group)))
        cases.append((sample,mass))
    check(sum(mass for _,mass in cases)==n**n,n)
    return cases

@lru_cache(None)
def interval(values):
    n=len(values)
    if n<2:return None,None
    ordered=sorted((sum(values[i] for i in case)/n,mass) for case,mass in draws(n))
    cum=0
    low=None
    for v,mass in ordered:
        cum+=mass
        if low is None and 40*cum>=n**n:low=v
        if 40*cum>=39*n**n:return low,v
    raise ValueError('incomplete bootstrap')

def paired(tab,labs,methods,series):
    for m in methods:
        if m=='H':continue
        for t in T:
            for field in ('R','R_minus_U','R_minus_F'):
                blocks={'system':defaultdict(list),'source':defaultdict(list)}
                for s in sorted(labs):
                    k=s,m,40000,'area',.2,t
                    if k not in series or series[k][field] is None:continue
                    ref=series[s,'H',40000,'area',.2,t][field]
                    other=series[k][field]
                    src=labs[s][0]['source_group']
                    blocks['system'][s].append(ref-other)
                    blocks['source'][src].append(ref-other)
                    tab['effects'].append(dict(other=m,threshold=t,metric=field,system=s,source=src,
                                               H=ref,alternative=other,effect=ref-other))
                for unit,pairs in blocks.items():
                    if not pairs:continue
                    vals=tuple(sorted(fmean(r) for r in pairs.values()))
                    lo,hi=interval(vals)
                    wins=sum(v>1e-12 for v in vals)
                    losses=sum(v< -1e-12 for v in vals)
                    tab['paired'].append(dict(other=m,threshold=t,metric=field,unit=unit,n=len(vals),
                        effect=fmean(vals),lo=lo,hi=hi,wins=wins,losses=losses,ties=len(vals)-wins-losses))

def analyze(root,out,verify,local):
    data=HERE/'inputs'
    tab=defaultdict(list)
    base=root/'results'
    labs=defaultdict(list)
    for r in read(base/'labels.csv'):
        check(float(r['low'])==float(r['high']) and not int(r['open_low']) and not int(r['open_high']),r['obs_id'])
        labs[r['system']].append(r)
    pred=defaultdict(dict)
    for r in read(root/'all_rounds/predictions.csv'):
        if r['variant']=='strict' and r['status']=='ok':
            pred[r['system'],r['model_id']][r['obs_id']]=float(r['score'])
    all_methods=sorted({m for s,m in pred})
    grid={}
    for r in read(data/'grid.csv'):
        s,m,n,b,q=r['system'],r['model_id'],int(r['cells']),r['mode'],float(r['q'])
        w=float(r['weight'])
        check(0<=w<=1 and int(r['tied'])+int(r['above'])<=n,'bounds')
        same(int(r['above'])+w*int(r['tied']),n*q,'budget')
        grid[s,m,n,b,q]=float(r['cut']),w
    centers=defaultdict(list)
    excluded={(r['system'],r['model_id'],int(r['cells'])) for r in read(data/'missing.csv')}
    complete={(s,m,n) for s,m,n,b,q in grid if b=='area'}
    check(not excluded & complete and excluded | complete == set(product(labs,all_methods,N)), 'grid coverage')
    for r in read(data/'centres.csv'):
        centers[r['system'],r['model_id']].append(xyz(r))
        same(sum(xyz(r)),1.,'centers')
    loc={(r['obs_id'],int(r['cells'])):int(r['centroids']) for r in read(data/'locations.csv')}
    snapped={}
    for r in read(data/'nearest.csv'):
        k=r['model_id'],int(r['cells']),r['obs_id']
        lo,x,hi=(float(r[v]) for v in ('minimum','mean','maximum'))
        check(0<=lo<=x+1e-14 and x<=hi+1e-14 and hi<=1. and (lo==hi or loc[k[2],k[1]]>1),'snap')
        snapped[k]=(x,lo,hi)
    source={}
    def data_key(r):
        return (r['system'],r['model_id'],int(r['cells']),r['mode'],float(r['q']),int(r['threshold']))
    if local:
        from extract import load_areas
        source=load_areas(local)[0]
    else:
        for r in read(base/'area.csv'):source[data_key(r)]=r
    seen=set()
    series={}
    grouped=defaultdict(list)
    nulls=defaultdict(list)
    dist={}
    for (s,m),obs in sorted(pred.items()):
        lab=labs[s]
        if len(obs)!=len(lab):continue
        ids=[r['obs_id'] for r in lab]
        y=[float(r['low']) for r in lab]
        scores=[obs[i] for i in ids]
        modes=[]
        for q in Q:
            cut,w,a=list_rule(scores,q,eps(m))
            modes.append((40000,'list',q,cut,w,a))
        for n in N:
            for q in Q:
                if (s,m,n,'area',q) not in grid:continue
                cut,w=grid[s,m,n,'area',q]
                a=classify(scores,cut,w,eps(m))
                modes.append((n,'area',q,cut,w,a))
                if q==.2:
                    sample=[snapped[m,n,i] for i in ids]
                    for b,col in [('nearest',0),('nearest_min',1),('nearest_max',2)]:
                        modes.append((n,b,q,None,None,[p[col] for p in sample]))
                    changes=[abs(x-p[0]) for x,p in zip(a,sample)]
                    tab['displacement'].append(dict(system=s,model_id=m,cells=n,points=len(y),
                        changed=sum(d>1e-10 for d in changes),mean_abs_change=fmean(changes),
                        ambiguous=sum(p[2]-p[1]>1e-10 for p in sample),
                        changed_ge5=sum(d>1e-10 and t>=5 for d,t in zip(changes,y))))
        if (s,m) in centers:
            cs=centers[s,m]
            check(len(cs)==2,'two centers')
            for r,p in zip(lab,scores):
                distance=min(max(abs(a-b) for a,b in zip(xyz(r),center)) for center in cs)
                same(-100*distance,p,(s,m,'distance'))
            for q in Q:
                rad=continuous(cs,q)
                a,b,inter,u=union(cs,rad)
                pr=[float(-p/100<=rad+1e-13) for p in scores]
                modes.append((0,'exact',q,None,None,pr))
                for n in N:
                    cut,w=grid[s,m,n,'area',q]
                    emp=classify(scores,cut,w,eps(m))
                    true_area=union(cs,-cut/100 if q<1 else 1.)[-1]
                    tab['geometry'].append(dict(system=s,model_id=m,q=q,cells=n,radius_atpct=100*rad,
                        area1=a,area2=b,intersection=inter,union=u,grid_radius_atpct=-cut if q<1 else None,
                        area_at_grid_cut=true_area,area_error=true_area-q,changed=sum(abs(t-x)>1e-10 for t,x in zip(emp,pr)),
                        on_boundary=sum(abs(-p/100-rad)<=1e-13 for p in scores)))
        if m.endswith('_mask'):
            for n in N:
                for (s1,m1,n1,b,q),(cut,w) in grid.items():
                    if (s1,m1,n1,b)==(s,m,n,'mask'):
                        modes.append((n,b,q,cut,w,classify(scores,cut,w,eps(m))))
        for n,b,q,cut,w,p in modes:
            if n==40000 and q==.2 and b in ('area','list') and max(y)>=5:
                nulls[m,b].append((y,p))
            for t in T:
                d=measures(y,p,t)
                key=s,m,n,b,q,t
                if b in ('area','list','mask'):
                    seen.add(key)
                    if key in source:
                        for k,v in dict(**d,cut=cut,boundary_weight=w).items():same(source[key][k],v,(key,k))
                series[key]=d
                grouped[m,n,b,q if b!='mask' else None,t].append(d)
                if (q==.2 and b in ('area','list','exact','nearest') and (t==5 or m in ('H','H15','W','D05_Ward'))) or b=='mask':
                    tab['by_system'].append(dict(system=s,model_id=m,cells=n,mode=b,q=q,threshold=t,**d))
    check(set(source)<=seen and len(seen)==51651,('original comparisons',len(seen),len(source)))
    check(len(snapped)==28503 and len(grid)==12879 and len(loc)==360,'grid archive')
    for (m,n,b,q,t),rows in sorted(grouped.items()):
        d=aggregate(rows,q)
        if (b in ('area','list','exact') and (n in (0,40000) or q==.2)) or b=='mask' or b=='nearest':
            tab['summary'].append(dict(model_id=m,mode=b,cells=n,q=q,threshold=t,**d))
    for m in all_methods:
        for t in T:
            systems=[s for s in sorted(labs) if all((s,m,n,'area',.2,t) in series for n in N)]
            if not systems:continue
            def get(n,b):return aggregate([series[s,m,n,b,.2,t] for s in systems],.2)
            ref=get(40000,'area')
            for n in N:
                a=get(n,'area')
                near=get(n,'nearest')
                pairs=[(series[s,m,n,'area',.2,t]['R'],series[s,m,40000,'area',.2,t]['R']) for s in systems]
                diffs=[abs(x-z) for x,z in pairs if x is not None]
                tab['convergence'].append(dict(model_id=m,threshold=t,cells=n,systems=len(systems),positive=a['positive'],
                    R=a['macro_R'],R_40000=ref['macro_R'],max_system_delta=max(diffs,default=None),
                    nearest=near['macro_R'],nearest_min=get(n,'nearest_min')['macro_R'],nearest_max=get(n,'nearest_max')['macro_R'],
                    list_same=get(40000,'list')['macro_R']))
    for b in ['area','list']:
        records=[]
        for (m,mode),g in sorted(nulls.items()):
            if mode!=b or len(g)!=2:continue
            ways,hits,p=exact_null(g)
            ag=aggregate(grouped[m,40000,b,.2,5],.2)
            records.append(dict(mode=b,model_id=m,systems=ag['systems'],macro_R=ag['macro_R'],U=ag['U_mixed'],gain=ag['gain'],
                                assignments=ways,at_least=hits,p_upper=p))
        prev=0.
        for i,r in enumerate(sorted(records,key=lambda r:r['p_upper'])):
            prev=max(prev,min(1.,r['p_upper']*(len(records)-i)))
            r['holm']=prev
        tab['conditional'].extend(records)
    paired(tab,labs,all_methods,series)
    if not verify:out.mkdir(parents=True,exist_ok=True)
    for name,rows in tab.items():make_csv(out/(name+'.csv'),rows,verify)
    print('OK | spatial rows',len(seen),'| original rows checked',len(source),'| outputs',{k:len(v) for k,v in tab.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--local',type=Path,help='also compare every row to the original sealed local runs')
    ap.add_argument('--check',action='store_true')
    a=ap.parse_args()
    analyze(a.root,a.out,a.check,a.local)
