"""Paired R9 estimates, block bootstrap and exact binomial sign tests. Standard library only."""
from collections import defaultdict
from pathlib import Path
from statistics import fmean
from math import comb,isclose,isfinite
from itertools import product
import sys,argparse,hashlib,json

HERE=Path(__file__).resolve().parent
REFS=('H','D05_Ward')
VARIANTS=('strict','blocked')
METRICS={'C':1,'hit2':1,'regret2':-1,'mae':-1}
UNITS=('system','source_group')
PLAN={'C':['negP','B_delta_Hmix','RF','X20_RF'],'hit2':['negP','B_delta_Hmix','RF','X20_RF'],
      'mae':['Median','X20_RF'],'R':['B_delta_Hmix','X21_C']}
KEY='variant reference other metric unit'.split()
def key(r):return tuple(r[k] for k in KEY)
def require(ok,why):
    if not ok:raise ValueError(why)
def same(x,y,ctx):
    require((x in ('',None) and y in ('',None)) or
            (x not in ('',None) and y not in ('',None) and isclose(float(x),float(y),rel_tol=2e-11,abs_tol=2e-12)),(ctx,x,y))
def sign(x):return int(x>1e-12)-int(x< -1e-12)
def test(w,l):
    n=w+l
    return min(1.,2*sum(comb(n,j) for j in range(min(w,l)+1))/2**n)
def holm(rows,column):
    # Monotonic step-down adjustment; equal p-values have the same adjusted p.
    prev=0.
    for j,r in enumerate(sorted(rows,key=lambda t:t['p_sign'])):
        prev=max(prev,min(1.,(len(rows)-j)*r['p_sign']))
        r[column]=prev

def run(root,check,runs):
    sys.path.insert(0,str(root.resolve()))
    from spatial.run import read,interval,make_csv,draws
    out=HERE/'tables'
    if not check:out.mkdir(exist_ok=True)
    def emit(name,items):make_csv(out/(name+'.csv'),items,check)
    series=read(root/'all_rounds/by_series.csv')
    methods={(r['variant'],r['model_id']):r for r in read(root/'unified/tables/methods.csv')}
    source=read(root/'unified/tables/contrasts.csv')
    paired={tuple(r[k] for k in KEY[:-1]):r for r in source}
    require(len(methods)==166 and len(paired)==len(source)==1124,'R9 method registry')
    panels=defaultdict(dict)
    for r in series:
        if r['variant'] not in VARIANTS:continue
        d=panels[r['variant'],r['model_id']]
        require(r['series'] not in d,'duplicate series')
        d[r['series']]=r
    require(len(panels)==156 and all(len(u)==9 for u in panels.values()),'strict and blocked')
    require(len(draws(9))==24310 and len(draws(7))==1716,'bootstrap counts')
    for n in range(10):
        for w in range(n+1):
            count=sum(abs(sum(x))>=abs(2*w-n) for x in product((-1,1),repeat=n))
            same(test(w,n-w),count/2**n,'sign enumeration')
    resolution=[]
    for n in range(1,16):
        for size in (1,2,4):
            first=next((w for w in range(n//2+1,n+1) if size*test(w,n-w)<=.05),None)
            resolution.append(dict(non_tied_blocks=n,tests=size,min_p=test(n,0),first_cutoff=.05/size,
                              needed_in_one_direction=first,attainable=first is not None,
                              p_at_boundary=test(first,n-first) if first else None,
                              min_first_holm=min(1.,size*test(n,0))))
    emit('resolution',resolution)
    totals={};detail=[];registry=set()
    for (v,m),other in sorted(panels.items()):
        meta=methods[v,m]
        for ref in REFS:
            if ref==m:continue
            base=panels[v,ref]
            require(base.keys()==other.keys(),'different series')
            for metric,direction in METRICS.items():
                keep=[i for i in sorted(base) if all(t[i]['full']=='True' and t[i][metric]!='' for t in (base,other))]
                if not keep:continue
                common=(v,ref,m,metric)
                comp=paired.get(common)
                if comp:registry.add(common)
                for unit in UNITS:
                    groups=defaultdict(list)
                    for i in keep:
                        require(base[i][unit]==other[i][unit],'group mismatch')
                        groups[base[i][unit]].append(i)
                    raw={}
                    for block,ids in sorted(groups.items()):
                        a,b=[fmean(float(tab[i][metric]) for i in ids) for tab in (base,other)]
                        raw[block]=a,b,direction*(a-b)
                    effects=[e for _,_,e in raw.values()]
                    require(all(map(isfinite,effects)),'nonfinite')
                    avg=fmean(effects)
                    n=len(effects)
                    lo,hi=interval(tuple(sorted(effects)))
                    w=sum(sign(x)>0 for x in effects)
                    loss=sum(sign(x)<0 for x in effects)
                    omitted=[]
                    desc=dict(variant=v,reference=ref,other=m,metric=metric,unit=unit)
                    for block,(a,b,e) in raw.items():
                        omit=fmean(d for k,(_,_,d) in raw.items() if k!=block) if n>1 else None
                        if omit!=None:omitted.append(omit)
                        detail.append(dict(**desc,block=block,series=len(groups[block]),ref_value=a,other_value=b,
                                           effect=e,without_block=omit,reversal=sign(omit)*sign(avg)<0 if omit!=None else None))
                    rev=sum(sign(x)*sign(avg)<0 for x in omitted)
                    row=dict(**desc,role=meta['role'],gate=meta['gate'],series=len(keep),full=len(keep)==9,
                             points=sum(int(base[i]['n']) for i in keep),n=n,
                             ref_mean=fmean(a for a,_,_ in raw.values()),other_mean=fmean(b for _,b,_ in raw.values()),
                             effect=avg,lo=lo,hi=hi,excludes_zero=(sign(lo)*sign(hi)>0 if lo!=None else None),
                             wins=w,ties=n-w-loss,losses=loss,p_sign=test(w,loss),p_holm_plan=None,p_holm_family=None,
                             p_holm_unified=None,planned=ref=='H' and m in PLAN.get(metric,[]),
                             family=comp['family'] if comp else '',reversals=rev if omitted else None,
                             min_after_drop=min(omitted,default=None),max_after_drop=max(omitted,default=None))
                    same(direction*(row['ref_mean']-row['other_mean']),avg,common)
                    if comp:
                        require(n==(9 if unit=='system' else 7) and row['full'],common)
                        same(avg,comp['effect_equal_systems' if unit=='system' else 'effect_equal_sources'],common)
                        if unit=='source_group':
                            for a,b in [('wins','positive'),('ties','zero'),('losses','negative'),('reversals','reversals'),
                                        ('min_after_drop','min_after_drop'),('max_after_drop','max_after_drop')]:
                                same(row[a],comp[b],common)
                    totals[key(row)]=row
                a,b=(totals[(*common,u)] for u in UNITS)
                changed=sign(a['effect'])*sign(b['effect'])<0
                a['weighting_reversal']=b['weighting_reversal']=changed
                if comp:require(str(changed)==comp['weighting_reversal'],common)
    require(registry==paired.keys(),'unified coverage')
    rows=list(totals.values())
    for v,u in product(VARIANTS,UNITS):
        for k in ('C','hit2','mae'):
            family=[r for r in rows if r['planned'] and (r['variant'],r['metric'],r['unit'])==(v,k,u)]
            require(len(family)==len(PLAN[k]) and {r['other'] for r in family}==set(PLAN[k]),(v,k,u))
            holm(family,'p_holm_plan')
    summary=[]
    for u in UNITS:
        groups=defaultdict(list)
        for r in rows:
            if r['unit']==u and r['family']:groups[r['variant'],r['metric'],r['family']].append(r)
        require(len(groups)==38,'Holm families')
        active=[r for g in groups.values() for r in g]
        holm(active,'p_holm_unified')
        for (v,k,f),g in sorted(groups.items()):
            holm(g,'p_holm_family')
            maximum=max(r['wins']+r['losses'] for r in g)
            floor=min(1.,len(g)*test(maximum,0))
            require(floor<=min(r['p_holm_family'] for r in g),'sign limit')
            summary.append(dict(unit=u,variant=v,metric=k,family=f,n=len(g),max_non_tied=maximum,
                           first_holm_floor=floor,attainable=floor<=.05,
                           excludes_zero=sum(r['excludes_zero'] for r in g),sign_05=sum(r['p_sign']<=.05 for r in g),
                           family_05=sum(r['p_holm_family']<=.05 for r in g),min_holm=min(r['p_holm_family'] for r in g),
                           all_05=sum(r['p_holm_unified']<=.05 for r in g),any_reversal=sum(r['reversals']>0 for r in g)))
    # Original four stages contain overlapping subsets of H comparisons. Check all rows, not only the last version.
    def verify(saved,ward):
        groups=defaultdict(list)
        for t in saved:
            a=totals[key(t)]
            for k in ('n','effect','lo','hi','wins','losses','ties','p_sign'):same(a[k],t[k],(key(t),k))
            if not ward:same(a['p_holm_plan'],t['p_holm'],key(t))
            else:groups[t['variant'],t['metric'],t['unit']].append(dict(a,old=t['p_holm']))
        for g in groups.values():
            holm([r for r in g if r['n']==max(t['n'] for t in g)],'old_adjusted')
            for r in g:same(r.get('old_adjusted'),r['old'],key(r))
    for name,ward in [('paired',False),('ward_paired',True)]:
        saved=[r for r in read(root/'results'/(name+'.csv')) if r['reference']==REFS[int(ward)]]
        verify(saved,ward)
        require(len(saved)==560,name)
    if runs:
        keys=set();checks=0
        for stage in ['lit01','lit02','lit03','lit04']:
            folder=runs/stage
            hashes={name:sha for sha,name in (s.split('  ',1) for s in (folder/'manifest.sha256').read_text().splitlines())}
            for name in ('config.json','paired.csv'):
                require(hashlib.sha256((folder/name).read_bytes()).hexdigest()==hashes[name],(stage,name))
            require(json.loads((folder/'config.json').read_text(encoding='utf-8-sig'))['contrasts']==PLAN,stage)
            saved=[r for r in read(folder/'paired.csv') if r['reference']=='H']
            verify(saved,False)
            checks+=len(saved)
            keys.update(key(t) for t in saved)
        require(keys=={k for k in totals if k[1]=='H'},'local coverage')
        print('H reference rows',checks,'distinct',len(keys))
    for k,r in totals.items():
        if r['other'] in REFS:
            other=totals[k[0],k[2],k[1],k[3],k[4]]
            same(r['effect'],-other['effect'],k)
            same(r['lo'],-other['hi'],k)
            same(r['hi'],-other['lo'],k)
    # Spatial positives exist in just two systems. Preserve the raw effects, no inference here.
    spatial=[r for r in read(root/'spatial/tables/effects.csv') if r['metric']=='R' and r['threshold']=='5'
             and r['other'] in PLAN['R']]
    require(len(spatial)==4 and {t['system'] for t in spatial}=={'Al-Co-Ho','Ce-Cu-Ga'},'R')
    for t in spatial:same(float(t['H'])-float(t['alternative']),t['effect'],'spatial')
    def cleaned(items):
        return [{k:(0. if isinstance(x,float) and abs(x)<1e-14 else x) for k,x in r.items()} for r in items]
    emit('paired',cleaned(rows))
    emit('blocks',cleaned(detail))
    emit('families',cleaned(summary))
    emit('planned',cleaned([r for r in rows if r['planned']]))
    emit('area',spatial)
    require(len(rows)==2416 and len(detail)==19160,'complete comparisons')
    require(sum(t['weighting_reversal'] for t in rows if t['family'] and t['unit']=='system')==54,'weighting')
    require(sum(t['reversals']>0 for t in rows if t['family'] and t['unit']=='source_group')==535,'sources')
    print('Paired R9',len(rows),'estimates,',len(detail),'block effects,',len(registry),'published contrasts')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=HERE.parent)
    p.add_argument('--runs',type=Path)
    p.add_argument('--check',action='store_true')
    run(**vars(p.parse_args()))
