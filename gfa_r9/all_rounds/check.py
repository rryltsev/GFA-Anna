"""Recheck all four R9 rounds without training files. Standard library only."""
from pathlib import Path
from collections import Counter, defaultdict
from statistics import fmean
from math import isfinite
import sys, argparse
def main(path):
    root=path.parent/'results'
    sys.path.insert(0,str(path.parent/'ward/fourth/src'))
    import verify_metrics as a
    y={k[0]:v for k,v in a.keyed(a.read(root,'labels'),'obs_id').items()}
    tables={}
    fields={'predictions':'variant model_id obs_id','summary':'variant model_id',
            'by_series':'variant model_id series','by_system':'variant model_id system'}
    lineage=a.keyed(a.read(path,'lineage'),'variant model_id')
    inputs=a.keyed(a.read(path,'inputs'),'stage table')
    for name,key in fields.items():
        t=tables[name]=a.keyed(a.read(path,name),key)
        old=a.keyed(a.read(root,name),key)
        a.require({k:v for k,v in t.items() if lineage[k[:2]]['in_lit04']=='True'}==old,name)
        stages=Counter(stage for k in t for stage in lineage[k[:2]]['stages'].split())
        first=Counter(lineage[k[:2]]['stages'].split()[0] for k in t)
        for stage,n in stages.items():
            a.check_row(inputs[stage,name],dict(rows=n,added=first[stage],repeated=n-first[stage]),(stage,name))
    s=tables['summary']
    a.same_keys(s,lineage,'series')
    p=tables['predictions']
    a.same_keys(p,((v,m,i) for v,m in s for i in y),'coverage')
    expected_systems=set()
    all_groups=defaultdict(list)
    for (v,m,i),r in p.items():
        label=y[i]
        a.check_row(r,dict(series=label['series_id'],system=label['system'],source_group=label['source_group']),i)
        a.require((r['status']=='ok')==bool(r['score']),i)
        all_groups[v,m,r['series']].append((float(label['low']),r))
    a.same_keys(all_groups,tables['by_series'],'series')
    scores=defaultdict(list)
    for (v,m,series),rows in all_groups.items():
        part=tables['by_series'][v,m,series]
        n=sum(bool(r['score']) for _,r in rows)
        a.check_row(part,dict(observed=len(rows),covered=n,full=str(n==len(rows))),series)
        if n<len(rows):continue
        key=v,m,part['system']
        a.require(key not in expected_systems,('R9 assumes a single series per system',key))
        expected_systems.add(key)
        eps=0 if m in ('gamma1','gamma2','gamma3','gamma3_clip','entropy') else 1e-9
        x=[float(r['score']) for _,r in rows]
        a.require(all(map(isfinite,x)),key)
        vals=a.ranking([t for t,_ in rows],x,eps)[0]
        vals.pop('slots')
        vals['mae']=fmean(abs(t-float(r['pred_mm'])) for t,r in rows) if all(r['pred_mm'] for _,r in rows) else None
        a.check_row(part,vals,key)
        a.check_row(tables['by_system'][key],vals,key)
        scores[v,m].append(vals)
    a.same_keys(expected_systems,tables['by_system'],'systems')
    for key,r in s.items():
        group=scores[key]
        vals={'systems':len(group),'pairs':sum(t['pairs'] for t in group)}
        for metric in ('C','hit2','best2','regret2','mae'):
            obs=[row[metric] for row in group if row[metric] is not None]
            vals[metric]=fmean(obs) if obs else None
        a.check_row(r,vals,key)
    print('OK', {name:len(t) for name,t in tables.items()},'usable',sum(bool(r['score']) for r in p.values()))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path(__file__).resolve().parent)
    main(parser.parse_args().input.resolve())
