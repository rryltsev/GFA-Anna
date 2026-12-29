"""Exact retrospective choice among measured R9 compositions. No model is fitted."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
import math
from pathlib import Path

INPUTS=('labels.csv','predictions.csv','summary.csv')
BUDGETS=('k1','k2','k3','k5','p10','p20','p30','p50')
METRICS=('best_mm','regret_mm','hit','share')
ZERO_TOL={'gamma1','gamma2','gamma3','gamma3_clip','entropy'}
RANDOM=('reference','uniform')


def size(budget,n):
    value=int(budget[1:])
    return min(n,value) if budget.startswith('k') else (n*value+99)//100


def average(items):
    values=list(items)
    return sum(values,Q(0))/len(values)


def boundaries(scores,k,tol):
    cut=sorted(scores,reverse=True)[k-1]
    fixed=[i for i,v in enumerate(scores) if v>cut+tol]
    boundary=[i for i,v in enumerate(scores) if abs(v-cut)<=tol]
    slots=k-len(fixed)
    assert 1<=slots<=len(boundary)
    return fixed,boundary,slots,cut


def distribution(y,fixed,tie,r):
    """CDF of the observed maximum. Uniform combinations of r boundary entries."""
    ways=math.comb(len(tie),r)
    floor=max((y[i] for i in fixed),default=Q(0))
    previous=0
    mass={}
    for a in sorted(set(y)):
        count=sum(y[i]<=a for i in tie)
        total=math.comb(count,r) if a>=floor else 0
        mass[a]=Q(total-previous,ways)
        previous=total
    assert previous==ways and sum(mass.values())==1 and min(mass.values())>=0
    best=sum(k*v for k,v in mass.items())
    optimum=max(y)
    assert min(y)<=best<=optimum
    return dict(best_mm=best,regret_mm=optimum-best,hit=mass[optimum],share=best/optimum)


def load(folder,reverse):
    data={}
    hashes={}
    for name in INPUTS:
        raw=(folder/name).read_bytes()
        hashes[name]=sha256(raw).hexdigest()
        rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
        data[name]=rows[::-1] if reverse else rows
    return data,hashes


def csv_bytes(rows):
    buf=io.StringIO(newline='')
    wr=csv.DictWriter(buf,fieldnames=tuple(rows[0]),lineterminator='\n')
    wr.writeheader()
    for r in rows:
        wr.writerow({k:format(float(v),'.16g') if isinstance(v,Q) else v for k,v in r.items()})
    return buf.getvalue().encode('utf-8-sig')


def build(folder,reverse=False):
    data,hashes=load(folder,reverse)
    raw=data['labels.csv']
    labels={r['obs_id']:r for r in raw}
    assert len(labels)==len(raw) and len(set(r['key'] for r in raw))==len(raw)
    systems=tuple(sorted({r['system'] for r in raw}))
    points={}
    targets={}
    sources={}
    for system in systems:
        rows=sorted([r for r in raw if r['system']==system],key=lambda r:r['obs_id'])
        assert len({r['series_id'] for r in rows})==len({r['source_group'] for r in rows})==1, \
            'This evaluation assumes one comparable series per system.'
        assert all(Q(r['low'])==Q(r['high'])>0 and r['open_low'] in ('0','False')
                   and r['open_high'] in ('0','False') for r in rows)
        points[system]=tuple(r['obs_id'] for r in rows)
        targets[system]=[Q(r['low']) for r in rows]
        sources[system]=rows[0]['source_group']
    summary={(r['variant'],r['model_id']):r for r in data['summary.csv']}
    assert len(summary)==len(data['summary.csv'])
    scores=defaultdict(dict)
    for r in data['predictions.csv']:
        pair=r['variant'],r['model_id']
        i=r['obs_id']
        assert pair in summary and i not in scores[pair]
        assert r['system']==labels[i]['system'] and r['series']==labels[i]['series_id']
        assert r['source_group']==labels[i]['source_group']
        score=float(r['score'] or 'nan')
        assert math.isfinite(score)==(r['status']=='ok')
        scores[pair][i]=score
    assert set(scores)==set(summary)
    pairs=sorted(scores)
    support={}
    for pair in pairs:
        assert set(scores[pair])==set(labels)
        support[pair]=tuple(s for s in systems if all(math.isfinite(scores[pair][i]) for i in points[s]))
        n=sum(len(points[s]) for s in support[pair])
        assert n==int(summary[pair]['complete_points']) and len(support[pair])==int(summary[pair]['systems'])
        assert sum(math.isfinite(x) for x in scores[pair].values())==int(summary[pair]['points'])
        assert n>0
    sets=sorted(set(support.values())|{systems},key=lambda q:(-len(q),q))
    names={q:('full' if q==systems else 'common_'+str(len(q))
               +('_'+str(j) if sum(len(t)==len(q) for t in sets)>1 else '')) for j,q in enumerate(sets)}
    panel_rows=[]
    for subset in sets:
        panel_rows.append(dict(panel=names[subset],systems=len(subset),points=sum(len(points[s]) for s in subset),
                         sources=len({sources[s] for s in subset}),included=' '.join(subset),
                         excluded=' '.join(s for s in systems if s not in subset),
                         native_models=sum(q==subset for q in support.values())))
    coverage=[dict(variant=v,model_id=k,native_panel=names[support[v,k]],
                   systems=len(support[v,k]),observed=len(raw),usable=sum(len(points[s]) for s in support[v,k]),
                   missing_systems=' '.join(s for s in systems if s not in support[v,k])) for v,k in pairs]
    support[RANDOM]=systems
    candidates=[]
    z={}
    details=[]
    checks=[]
    differences=[]
    for system in systems:
        y=targets[system]
        for j,i in enumerate(points[system],1):
            candidates.append(dict(system=system,index=j,obs_id=i,formula=labels[i]['formula'],Dmax_mm=y[j-1],
                                   optimum=y[j-1]==max(y),source_group=sources[system]))
    for pair in [RANDOM]+pairs:
        v,k=pair
        tol=0. if k in ZERO_TOL else 1.e-9
        for system in support[pair]:
            y=targets[system]
            n=len(y)
            sc=[0.]*n if pair==RANDOM else [scores[pair][i] for i in points[system]]
            oldbest=oldhit=Q(0)
            for budget in sorted(BUDGETS,key=lambda b:size(b,n)):
                h=size(budget,n)
                fixed,tie,r,cut=boundaries(sc,h,tol)
                vals=distribution(y,fixed,tie,r)
                if pair==RANDOM:
                    leaders=y.count(max(y))
                    assert vals['hit']==1-Q(math.comb(n-leaders,h),math.comb(n,h))
                if k in ('Median','Random'):
                    assert vals==z[RANDOM,system,budget]
                if h==n:
                    assert vals['hit']==vals['share']==1
                assert vals['best_mm']>=oldbest and vals['hit']>=oldhit
                oldbest,oldhit=vals['best_mm'],vals['hit']
                z[pair,system,budget]=vals
                ids=lambda ix:' '.join(str(i+1) for i in sorted(ix))
                details.append(dict(variant=v,model_id=k,system=system,budget=budget,n=n,k=h,
                                    optimum_mm=max(y),leaders=y.count(max(y)),**vals,
                                    boundary_slots=r,boundary_n=len(tie),ways=math.comb(len(tie),r),
                                    fixed_indices=ids(fixed),boundary_indices=ids(tie)))
                if budget=='k2' and pair!=RANDOM:
                    for e,name in [(0.,'hit2_exact'),(1.e-9,'hit2_tol')]:
                        sure,pool,need,_=boundaries(sc,h,e)
                        vals[name]=distribution(y,sure,pool,need)['hit']
                    if vals['hit2_exact']!=vals['hit2_tol']:
                        differences.append(dict(variant=v,model_id=k,system=system,exact=vals['hit2_exact'],
                            tol=vals['hit2_tol'],main=vals['hit'],cut=format(cut,'.17g'),
                            indices=ids(pool),scores=' '.join(format(sc[i],'.17g') for i in pool),
                            y_mm=' '.join(str(float(y[i])) for i in pool)))
        if pair!=RANDOM:
            tested={'hit2':'hit','best2':'best_mm','regret2':'regret_mm','hit2_exact':'hit2_exact','hit2_tol':'hit2_tol'}
            check=dict(variant=v,model_id=k,panel=names[support[pair]],tolerance=tol)
            errors=[]
            for field,key in tested.items():
                actual=average(z[pair,s,'k2'][key] for s in support[pair])
                source=float(summary[pair][field])
                errors.append(abs(float(actual)-source))
                check[field]=actual
                check['lit04_'+field]=source
            check.update(max_abs_error=max(errors),delta_exact_vs_main=check['hit2_exact']-check['hit2'])
            assert check['max_abs_error']<1.e-12,(pair,check)
            checks.append(check)
    # Evaluate every eligible model on the same subset as a partially covered predictor.
    aggregate=[]
    for subset in sets:
        panel=names[subset]
        for pair in [RANDOM]+pairs:
            if not set(subset)<=set(support[pair]):
                continue
            for budget in BUDGETS:
                costs=[size(budget,len(points[s])) for s in subset]
                a=[z[pair,s,budget] for s in subset]
                base=[z[RANDOM,s,budget] for s in subset]
                gains=[r['best_mm']-u['best_mm'] for r,u in zip(a,base)]
                row=dict(panel=panel,variant=pair[0],model_id=pair[1],budget=budget,systems=len(subset),
                    total_k=sum(costs),min_k=min(costs),max_k=max(costs),
                    **{key:average(r[key] for r in a) for key in METRICS},
                    gain_mm=average(gains),gain_hit=average(r['hit']-u['hit'] for r,u in zip(a,base)),
                    gain_share=average(r['share']-u['share'] for r,u in zip(a,base)),
                    wins=sum(x>0 for x in gains),ties=sum(x==0 for x in gains),losses=sum(x<0 for x in gains))
                aggregate.append(row)
    leaders=[]
    for v in ['strict','blocked']:
        for budget in BUDGETS:
            eligible=[r for r in aggregate if r['panel']=='full' and r['variant']==v and r['budget']==budget]
            if not eligible:
                continue
            ref=next(r for r in aggregate if r['panel']=='full' and r['variant']=='reference' and r['budget']==budget)
            row=dict(variant=v,budget=budget,total_k=ref['total_k'],models=len(eligible))
            for key in ['best_mm','hit','share']:
                val=max(r[key] for r in eligible)
                row[key]=val
                row[key+'_models']=' '.join(r['model_id'] for r in eligible if r[key]==val)
                row[key+'_random']=ref[key]
            leaders.append(row)
    details.sort(key=lambda r:(r['variant'],r['model_id'],r['system'],BUDGETS.index(r['budget'])))
    outputs={'full.csv':[r for r in aggregate if r['panel']=='full'],
             'common.csv':[r for r in aggregate if r['panel']!='full'],
             'by_system.csv':details,'candidates.csv':candidates,'panels.csv':panel_rows,
             'coverage.csv':coverage,'hit2_check.csv':checks,'tie_changes.csv':differences,
             'leaders.csv':leaders}
    files={name:csv_bytes(rows) for name,rows in outputs.items() if rows}
    report={'inputs':hashes,'outputs':{k:sha256(x).hexdigest() for k,x in files.items()},
            'rows':{k:len(rows) for k,rows in outputs.items()},'n_models':len(pairs),
            'hit2_lit04_max_error':max(r['max_abs_error'] for r in checks),
            'hit2_changed_if_exact':sum(r['delta_exact_vs_main']!=0 for r in checks)}
    files['checks.json']=(json.dumps(report,indent=2,sort_keys=True)+'\n').encode()
    return files


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    assert args.out.resolve()!=args.input.resolve()
    outputs=build(args.input)
    assert outputs==build(args.input,reverse=True)
    args.out.mkdir(parents=True,exist_ok=True)
    for name,content in outputs.items():
        (args.out/name).write_bytes(content)
    print('PASS rows reversed, summary reconciled',json.loads(outputs['checks.json'])['rows'])


if __name__=='__main__':
    main()
