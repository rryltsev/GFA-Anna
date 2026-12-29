"""Offline evaluation for the M12 random element table experiment. Python standard library."""
from pathlib import Path
import sys,csv,statistics as st,math,io,argparse
from collections import defaultdict
HERE=Path(__file__).resolve().parent
BASE=20261228
SEEDS=list(range(20261401,20261501))
FIELDS=('C','hit2','best2','mae','gain_mm')
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def ensure(x,reason):
    if not x:raise ValueError(reason)
def same(x,y):
    ensure(math.isclose(float(x),float(y),abs_tol=2e-12,rel_tol=1e-12),(x,y))
def stats(vals):
    order=sorted(vals)
    def quant(q):
        h=(len(vals)-1)*q
        return order[int(h)]+(h-int(h))*(order[math.ceil(h)]-order[int(h)])
    return dict(n=len(vals),mean=st.fmean(vals),sd=st.stdev(vals),minimum=order[0],p05=quant(.05),
                median=st.median(vals),p95=quant(.95),maximum=order[-1])
def results(y,p,rank):
    t=rank(y,p,1e-9)[0]
    # Independent formula using every unordered pair and the admissible population at the cutoff.
    comp=[(x-z)*(a-b)>0 if abs(a-b)>1e-9 else .5 for i,(x,a) in enumerate(zip(y,p))
          for z,b in zip(y[:i],p[:i]) if x!=z]
    same(st.fmean(comp),t['C'])
    cut=sorted(p,reverse=True)[1]
    certain=[x for x,b in zip(y,p) if b>cut+1e-9]
    tied=sorted(x for x,b in zip(y,p) if cut-1e-9<=b<=cut+1e-9)
    if certain:
        probs=[(max(x,certain[0]),1/len(tied)) for x in tied]
    else:
        probs=[(x,i/math.comb(len(tied),2)) for i,x in enumerate(tied)]
    same(sum(pr for x,pr in probs if x==max(y)),t['hit2'])
    same(sum(x*pr for x,pr in probs),t['best2'])
    return dict(C=t['C'],hit2=t['hit2'],best2=t['best2'],mae=st.fmean(abs(x-z) for x,z in zip(y,p)))
def weighted(per,groups,weight):
    def mean(k):
        if weight=='system':return st.fmean(per[s][k] for s in sorted(per))
        return st.fmean(st.fmean(per[s][k] for s in sorted(per) if groups[s]==g) for g in sorted(set(groups.values())))
    return {k:mean(k) for k in FIELDS}
def compare(vals,v,metric):
    d=[(x-v)*(-1 if metric=='mae' else 1) for x in vals]
    return dict(better=sum(x>1e-12 for x in d),tied=sum(abs(x)<=1e-12 for x in d),
                worse=sum(x< -1e-12 for x in d),mean_advantage=st.fmean(d))
def main(root,inputs,out,check):
    sys.path.insert(0,str(root/'ward/fourth/src'))
    from verify_metrics import ranking
    lab=read(root/'results/labels.csv')
    bysys=defaultdict(list)
    groups={}
    for r in lab:
        bysys[r['system']].append(r['obs_id'])
        groups[r['system']]=r['source_group']
    labels={r['obs_id']:float(r['low']) for r in lab}
    ref={(r['variant'],r['model_id'],r['system']):r for r in read(root/'all_rounds/by_system.csv')}
    original={(r['variant'],r['model_id'],r['obs_id']):float(r['pred_mm']) for r in read(root/'all_rounds/predictions.csv')
              if r['model_id'] in ('M12_random5','M12_random22')}
    summaries={(r['variant'],r['model_id']):r for r in read(root/'all_rounds/summary.csv')}
    random={s:float(ref['strict','Random',s]['best2']) for s in bysys}
    ensure(len(labels)==120 and len(bysys)==9 and len(set(groups.values()))==7,'R9')
    tab=defaultdict(list)
    variants=['strict','blocked'] if (inputs/'blocked.csv').is_file() else ['strict']
    ensure(not check or len(variants)==2,'missing blocked')
    for v in variants:
        rows=read(inputs/(v+'.csv'))
        preds={(int(r['table_seed']),int(r['properties']),r['obs_id']):float(r['pred_mm']) for r in rows}
        ensure(len(preds)==len(rows)==24240 and all(math.isfinite(x) and x>0 for x in preds.values()),v)
        summary={}
        for seed in [BASE,*SEEDS]:
            for k in (5,22):
                metrics={}
                name=f'M12_random{k}'
                for s,ids in sorted(bysys.items()):
                    vals=[preds[seed,k,i] for i in ids]
                    if seed==BASE:
                        for i,x in zip(ids,vals):same(original[v,name,i],x)
                    z=results([labels[i] for i in ids],vals,ranking)
                    z['gain_mm']=z['best2']-random[s]
                    metrics[s]=z
                    if seed==BASE:
                        for key in FIELDS[:-1]:same(ref[v,name,s][key],z[key])
                    tab['systems'].append(dict(variant=v,table_seed=seed,properties=k,system=s,**z))
                for unit in ('system','source'):
                    agg=weighted(metrics,groups,unit)
                    if seed==BASE and unit=='system':
                        for key in FIELDS[:-1]:same(summaries[v,name][key],agg[key])
                    summary[unit,seed,k]=agg
                    tab['runs'].append(dict(variant=v,table_seed=seed,properties=k,weight=unit,**agg))
        for unit in ('system','source'):
            for key in FIELDS:
                for k in (5,22):
                    vals=[summary[unit,j,k][key] for j in SEEDS]
                    original_score=summary[unit,BASE,k][key]
                    meta=dict(variant=v,weight=unit,properties=k,metric=key)
                    tab['distribution'].append(dict(**meta,**stats(vals),original=original_score,**compare(vals,original_score,key)))
                    targets=[f'M12_phys{k}','H','D05_Ward','D20_multi','M12_frac']
                    for model in targets:
                        d={s:{a:float(ref[v,model,s][a]) for a in FIELDS[:-1]} for s in bysys}
                        for s in bysys:d[s]['gain_mm']=d[s]['best2']-random[s]
                        bench=weighted(d,groups,unit)[key]
                        tab['comparisons'].append(dict(**meta,reference=model,value=bench,**compare(vals,bench,key)))
                    if key=='gain_mm':
                        tab['comparisons'].append(dict(**meta,reference='uniform',value=0,**compare(vals,0,key)))
                diff=[summary[unit,j,22][key]-summary[unit,j,5][key] for j in SEEDS]
                tab['paired'].append(dict(variant=v,weight=unit,metric=key,**stats(diff),**compare(diff,0,key)))
    if not check:out.mkdir(exist_ok=True,parents=True)
    for name,rows in tab.items():
        path=out/(name+'.csv')
        buf=io.StringIO()
        w=csv.DictWriter(buf,rows[0],lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(x,'.12g') if isinstance(x,float) else x for k,x in r.items()})
        if check:ensure(path.read_bytes()==buf.getvalue().encode(),name)
        else:path.write_bytes(buf.getvalue().encode())
    print('OK | M12 random properties |',variants,{k:len(x) for k,x in tab.items()})
if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--root',type=Path,default=HERE.parents[1])
    arg.add_argument('--inputs',type=Path,default=HERE/'inputs')
    arg.add_argument('--out',type=Path,default=HERE/'tables')
    arg.add_argument('--check',action='store_true')
    main(**vars(arg.parse_args()))
