"""Offline audit using the original timings and the published R9 scores. Standard library."""
from collections import defaultdict
from pathlib import Path
import sys,argparse
from statistics import median
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from ties import evaluate,check,same,PCTS

def summarize(rows):
    times=[float(r['total_s']) for r in rows]
    fields=['centre_s','H_s','select_s','features_s','infer_s','sort_s']
    return dict(reps=len(times),med_s=median(times),min_s=min(times),max_s=max(times),
                **{k:median(float(r[k]) for r in rows) for k in fields})

def timing(root,inputs,tab,read):
    costs={int(r['pct']):r for r in read(root/'filter/results/costs.csv')}
    systems=sorted({r['system'] for r in read(root/'results/labels.csv')})
    n={s:int(costs[100][s]) for s in systems}
    prep=read(inputs/'preparation.csv')
    raw=read(inputs/'timing.csv')
    reps=sorted({int(r['rep']) for r in raw})
    check(len(reps)>=3 and reps==list(range(len(reps))),reps)
    check(len(prep)==len(reps)*len(n) and len(raw)==len(prep)*31,'shape')
    check(len({r['workers'] for r in prep})==1,'workers')
    for s in systems:
        part=[r for r in prep if r['system']==s]
        check(sorted(int(r['rep']) for r in part)==reps,s)
        row=dict(system=s,workers=int(part[0]['workers']),jvm_load_s=float(part[0]['jvm_load_s']))
        for k in ('centre_s','mesh_setup_s'):
            vals=[float(r[k]) for r in part]
            row[k]=median(vals);row['min_'+k]=min(vals);row['max_'+k]=max(vals)
        tab['setup'].append(row)
    values=defaultdict(list)
    for r in raw:
        s,d,m,p,reuse=r['system'],r['domain'],r['method'],int(r['pct']),r['reuse']
        check(s in n and d in ['panel','grid'],s)
        size=40000 if d=='grid' else n[s]
        check(int(r['n'])==size and p in (*PCTS,0),'size')
        k=max(2,(size*p+99)//100)
        same(k,r['k'])
        if d=='panel' and p:same(costs[p][s],k)
        bypass=m=='H_only' or (m=='H_skip' and k==2)
        same(r['ward_rows'],0 if bypass or reuse=='predictions' else k)
        check(0<=float(r['err_H'])<1e-10 and 0<=float(r['err_Ward'])<1e-10,'forecast')
        ts=[float(r[f]) for f in ['centre_s','H_s','select_s','features_s','infer_s','sort_s']]
        check(min(ts)>=0 and sum(ts)>0,'clock');same(sum(ts),r['total_s'])
        values[d,m,p,reuse,s].append(r)
    routes=set()
    for (d,m,p,reuse,s),rows in sorted(values.items()):
        check(sorted(int(r['rep']) for r in rows)==reps,'replicates')
        routes.add((d,m,p,reuse))
        tab['system_times'].append(dict(domain=d,method=m,pct=p,reuse=reuse,system=s,n=rows[0]['n'],k=rows[0]['k'],
                                  ward_rows=rows[0]['ward_rows'],**summarize(rows)))
    check(len(routes)==31,'timing routes')
    totals={}
    for d,m,p,reuse in sorted(routes):
        combo=(d,m,p,reuse)
        data=[values[(*combo,s)] for s in systems]
        medians=[median(float(r['total_s']) for r in a) for a in data]
        full=[{int(r['rep']):r for r in a} for a in data]
        agg=[{k:sum(float(group[j][k]) for group in full) for k in
              ('centre_s','H_s','select_s','features_s','infer_s','sort_s','total_s')} for j in reps]
        info=dict(domain=d,method=m,pct=p,reuse=reuse,
                  n=sum(int(a[0]['n']) for a in data),k=sum(int(a[0]['k']) for a in data),
                  ward_rows=sum(int(a[0]['ward_rows']) for a in data),median_system_s=median(medians),**summarize(agg))
        if d=='panel' and m in ('H','H_skip'):
            control=next(r for r in tab['sensitivity'] if r['policy']=='uniform' and r['rep']==0 and r['pct']==p)
            same(info['k'],control['retained'])
            if m=='H_skip':same(info['ward_rows'],control['ward_needed'])
        totals[combo]=info
    for (d,m,p,reuse),r in totals.items():
        base='new' if reuse=='centres' else reuse
        direct=totals[d,'direct',100,base]
        t=direct['med_s'];elapsed=r['med_s']
        r.update(direct_s=t,speedup=t/elapsed,saved_s=t-elapsed,
                 linear_limit_s=(1-r['k']/r['n'])*t if m=='H' else None)
        tab['times'].append(r)
    for d in ('panel','grid'):
        for reuse in ('new','features','predictions'):
            for s in systems:
                direct=values[d,'direct',100,reuse,s]
                screened=values[d,'H',20,reuse,s]
                def med(rows):return median(float(z['total_s']) for z in rows)
                t=med(direct);u=med(screened)
                first=median(sum(float(z[k]) for k in ['centre_s','H_s','select_s']) for z in screened)
                ratio=int(screened[0]['k'])/int(screened[0]['n'])
                limit=t*(1-ratio)
                tab['break_even'].append(dict(domain=d,system=s,reuse=reuse,retained=ratio,filter_s=first,
                       limit_s=limit,direct_s=t,screened_s=u,expected_faster=int(first<limit),
                       faster=int(u<t),speedup=t/u))

def additional(root,inputs,tab,read):
    expected={r['system']:int(r['n']) for r in tab['outcomes'] if r['rep']==0}
    for run,fields in [('fresh',['filter_s','jvm_load_s','remaining_s']),('shared',['input_s','first_s','second_s'])]:
        raw=read(inputs/(run+'.csv'))
        reps=sorted({int(r['rep']) for r in raw})
        check(len(reps)>=3 and reps==list(range(len(reps))),run)
        fields=fields+['total_s']
        store={}
        for r in raw:
            d,m,s=r['domain'],r['method'],r['system']
            n=expected[s] if d=='panel' else 40000
            k=n if m=='direct' else max(2,(n+4)//5)
            check((int(r['n']),int(r['k']))==(n,k),r)
            check(int(r['workers'])==tab['setup'][0]['workers'],r)
            check(0<=float(r['err_Ward'])<1e-10 and 0<=float(r['err_GFA' if run=='shared' else 'err_H'])<1e-10,r)
            if run=='shared':
                same(r['classifier_rows'],n+(k if m=='separate' else 0))
                same(r['regressor_rows'],k)
            else:same(r['ward_rows'],0 if k==2 and m=='H_skip' else k)
            vals={key:float(r[key]) for key in fields}
            check(min(vals.values())>=0 and vals['total_s']>0,r)
            same(vals['total_s'],sum(vals[key] for key in fields[:-1]))
            store[d,m,s,int(r['rep'])]=vals
        check(len(store)==len(raw)==len(expected)*len(reps)*(5 if run=='fresh' else 6),run)
        for d in ('grid','panel'):
            methods=['direct','separate','shared'] if run=='shared' else ['direct','H']+(['H_skip'] if d=='panel' else [])
            for s in [*sorted(expected),'all']:
                for m in methods:
                    members=sorted(expected) if s=='all' else [s]
                    values=[{key:sum(store[d,m,system,i][key] for system in members) for key in fields} for i in reps]
                    times=[v['total_s'] for v in values]
                    if m=='direct':direct=median(times)
                    tab[run+'_times'].append(dict(domain=d,system=s,method=m,reps=len(reps),min_s=min(times),max_s=max(times),
                            speedup=direct/median(times),**{key:median(v[key] for v in values) for key in fields}))
    filters={(r['filter'],int(r['pct'])):r for r in read(root/'filter/results/filters.csv') if r['second']=='D05_Ward'}
    for stage in ('Random','H','D05_GFA'):
        z=filters[stage,20]
        for d in ('grid','panel'):
            if stage=='D05_GFA':
                t=next(r for r in tab['shared_times'] if r['method']=='shared' and r['domain']==d and r['system']=='all')
                elapsed=t['total_s']
            else:
                t=next(r for r in tab['times'] if r['method']==('random' if stage=='Random' else 'H')
                       and r['domain']==d and r['pct']==20 and r['reuse']=='new')
                elapsed=t['med_s']
            tab['comparison'].append(dict(domain=d,stage=stage,pct=20,total_s=elapsed,speedup=t['speedup'],
                                    hit2=float(z['hit2']) if d=='panel' else None,best_mm=float(z['best2_mm']) if d=='panel' else None))

def main(root,inputs,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import read,make_csv
    tab=defaultdict(list)
    evaluate(root,tab,read)
    timing(root,inputs,tab,read)
    additional(root,inputs,tab,read)
    if not verify:out.mkdir(parents=True,exist_ok=True)
    for name,rows in tab.items():make_csv(out/(name+'.csv'),rows,verify)
    print('OK | Ward time and shortlists |',{k:len(v) for k,v in tab.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--inputs',type=Path,default=HERE)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',action='store_true',dest='verify')
    main(**vars(ap.parse_args()))
