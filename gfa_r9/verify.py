"""Offline reanalysis of the published R9 tables. Python 3.10+, standard library."""
from pathlib import Path
from collections import defaultdict
from statistics import fmean
import hashlib, sys, json
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "ward/fourth/src"))
import verify_metrics as a

def checksums():
    root = HERE / "results"
    for line in (HERE / "results.sha256").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ",1)
        f = (root / name).resolve()
        a.require(f.is_relative_to(root),name)
        b = f.read_bytes()
        if f.suffix not in (".xlsx",".docx",".png"):
            b = b.replace(b"\r\n",b"\n")
        a.require(hashlib.sha256(b).hexdigest()==expected, name)

def verify(root):
    r = lambda k:a.read(root,k)
    labels = {k[0]:v for k,v in a.keyed(r('labels'),'obs_id').items()}
    pred = a.keyed(r('predictions'),'variant model_id obs_id')
    groups = a.keyed(r('by_series'),'variant model_id series')
    systems = a.keyed(r('by_system'),'variant model_id system')
    summary = a.keyed(r('summary'),'variant model_id')
    a.require(len(labels)==120 and len(pred)==9120 and len(summary)==76,'R9 dimensions')
    a.same_keys(pred,((v,m,i) for v,m in summary for i in labels),'prediction coverage')
    a.require(sum(t['status']=='missing' for t in pred.values())==295,'missing scores')
    pick = lambda d,ward:{k:v for k,v in d.items() if (k[1] in a.MODELS)==ward}
    new = pick(pred,True)
    n = a.audit_predictions(root,labels,new)
    calculated = a.audit_series(labels,new,pick(groups,True))
    a.audit_aggregates(calculated,pick(systems,True),pick(summary,True))
    nc = a.audit_pairs(root,pick(groups,False),calculated)
    by = defaultdict(list)
    for (v,m,i),p in pred.items():
        y = labels[i]
        a.check_row(p,dict(system=y['system'],series=y['series_id'],source_group=y['source_group']),i)
        a.require((p["status"]=="ok")==bool(p["score"]),i)
        by[v,m,y['series_id']].append((y,p))
    a.same_keys(groups,by,'series')
    complete = defaultdict(list)
    for (v,m,s),rows in by.items():
        part=groups[v,m,s]
        k=sum(bool(p["score"]) for y,p in rows)
        a.check_row(part,dict(observed=len(rows),covered=k,full=str(k==len(rows))),s)
        if k!=len(rows): continue
        # R9 has exactly one test series per system.
        sysname=rows[0][0]['system']
        obs=[float(y['low']) for y,p in rows]
        score=[float(p['score']) for y,p in rows]
        tol=0 if m in ('gamma1','gamma2','gamma3','gamma3_clip','entropy') else 1e-9
        stats=a.ranking(obs,score,tol)[0]
        stats.pop('slots')
        stats['mae']=None
        if all(p['pred_mm'] for y,p in rows):
            stats['mae']=fmean(abs(float(p['pred_mm'])-float(y['low'])) for y,p in rows)
        for t in [part,systems[v,m,sysname]]:
            a.check_row(t,stats,(v,m,s))
        complete[v,m].append(stats)
    a.same_keys(complete,summary,'summaries')
    for key,rows in complete.items():
        stats={'systems':len(rows)}
        for metric in ('C','hit2','best2','regret2','mae'):
            vals=[p[metric] for p in rows if p[metric] is not None]
            stats[metric]=fmean(vals) if vals else None
        a.check_row(summary[key],stats,key)
    for filename in ['leakage','extension_test']:
        a.require(json.loads((root/'checks'/(filename+'.json')).read_text('utf-8'))['passed'],filename)
    print(f"OK | {len(pred)} prediction entries | {len(systems)} complete model-system evaluations | "
          f"{len(summary)} summaries | {n} Ward seed rows | {nc} Ward contrasts")
if __name__=='__main__':
    checksums()
    verify(HERE/'results')
