"""Aggregate paired feature-ablation fits for the historical R9 stress panels."""
from collections import defaultdict
from statistics import fmean,pstdev
from pathlib import Path
import argparse,sys,math,hashlib
HERE=Path(__file__).resolve().parent
KEYS=('C','hit2','best2','mae')
MODELS=('RF_base','RF_BP','RF_BPH','RF_BPW','RF_BPfixed','RF_BPpad','RF_BPmin')
GROUPS=['original']+[f'T{j:02d}' for j in range(1,11)]
def sign(x):return int(x>1e-10)-int(x< -1e-10)
def equal(x,y):
    if not abs(x-float(y))<1e-10:raise ValueError((x,y))

def run(root,check):
    if not __debug__:raise RuntimeError('Enable assertions')
    root=root.resolve()
    sys.path[:0]=[str(root),str(root/'stress')]
    from panels import folds,labels,read
    from spatial.run import make_csv
    from ward.fourth.src.verify_metrics import ranking
    dest=HERE/'tables'
    if not check:dest.mkdir(exist_ok=True)
    def emit(name,rows):make_csv(dest/(name+'.csv'),rows,check)
    paths=[HERE/'predictions.csv',root/'h_feature/design.csv',root/'stress/inputs/cases.csv',root/'results/labels.csv']
    emit('digests',[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()) for f in paths])
    d=labels(root)
    panels=defaultdict(dict)
    groups={}
    for c,s,tr,te in folds(root):
        panels[c][s]=te
        groups[c,s]=tuple(tr)
    assert len(set(groups.values()))==76 and len(groups)==110
    score={}
    cache={}
    for r in read(HERE/'predictions.csv'):
        c,i,g=r['case'],r['obs_id'],r['group']
        k=groups[c,d[i]['system']],i,g
        p={m:float(r[m]) for m in MODELS}
        assert (c,i,g) not in score and all(math.isfinite(x) and x>0 for x in p.values())
        assert cache.setdefault(k,p)==p
        score[c,i,g]=p
    assert set(score)=={(c,i,g) for c,b in panels.items() for te in b.values() for i in te for g in GROUPS}
    assert len(score)==15532
    saved={(r['weight'],r['model'],int(r['rep'])):r for r in read(root/'h_feature/tables/runs.csv')
           if r['variant']=='strict' and r['kind'] in ('original','triple')}
    assert len(saved)==154
    old={(r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv')
         if r['variant']=='strict' and r['model_id'] in MODELS[:5]}
    assert len(old)==600
    for (m,i),r in old.items():equal(score['all',i,'original'][m],r['pred_mm'])
    metrics={}
    means=[];paired=[];contribution=[]
    for c,blocks in panels.items():
        src={s:d[te[0]]['source_group'] for s,te in blocks.items()}
        sources=sorted(set(src.values()))
        for mode in ('fixed','scenario'):
            case='all' if mode=='fixed' else c
            vals={}
            for m in MODELS:
                for j,g in enumerate(GROUPS):
                    for s,te in blocks.items():
                        y=[float(d[i]['low']) for i in te]
                        p=[score[case,i,g][m] for i in te]
                        v=ranking(y,p,1e-9)[0]
                        vals[m,g,s]=dict(C=v['C'],hit2=v['hit2'],best2=v['best2'],mae=fmean(abs(a-b) for a,b in zip(y,p)))
                    for weight in ('system','source'):
                        def avg(key):
                            w={s:vals[m,g,s][key] for s in blocks}
                            if weight=='system':return fmean(w.values())
                            return fmean(fmean(w[s] for s in w if src[s]==u) for u in sources)
                        row={k:avg(k) for k in KEYS}
                        metrics[c,mode,weight,m,g]=row
                        if c=='all':
                            for k in KEYS:equal(row[k],saved[weight,m,j][k])
            for weight in ('system','source'):
                for m in MODELS:
                    info=dict(case=c,mode=mode,weight=weight,model=m,systems=len(blocks),sources=len(sources))
                    orig=metrics[c,mode,weight,m,'original']
                    means.append(dict(**info,**{'original_'+k:orig[k] for k in KEYS},
                                      **{k:fmean(metrics[c,mode,weight,m,g][k] for g in GROUPS[1:]) for k in KEYS}))
                    if m=='RF_BPH':continue
                    for k in KEYS:
                        orient=-1 if k=='mae' else 1
                        def effect(g,kind):
                            return orient*(metrics[c,kind,weight,'RF_BPH',g][k]-metrics[c,kind,weight,m,g][k])
                        delta=[effect(g,mode) for g in GROUPS[1:]]
                        gain=fmean(delta)
                        paired.append(dict(**info,metric=k,original=effect('original',mode),gain=gain,sd=pstdev(delta),
                               minimum=min(delta),maximum=max(delta),win=sum(sign(x)>0 for x in delta),
                               tie=sum(sign(x)==0 for x in delta),loss=sum(sign(x)<0 for x in delta),
                               gain_change_from_fixed=gain-fmean(effect(g,'fixed') for g in GROUPS[1:])))
                        if m=='RF_BP' and weight=='system':
                            parts=[]
                            for s in blocks:
                                val=fmean(orient*(vals['RF_BPH',g,s][k]-vals[m,g,s][k]) for g in GROUPS[1:])
                                parts.append(val)
                                contribution.append(dict(case=c,mode=mode,metric=k,system=s,n=len(blocks[s]),gain=val))
                            equal(fmean(parts),gain)
    assert len(means)==364 and len(paired)==1248 and len(contribution)==880
    emit('means',means)
    emit('paired',paired)
    emit('vs_BP',contribution)
    print('R9 stress H: 15532 rows, 154 reference runs, 600 predictions,',len(paired),'contrasts')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--check',action='store_true')
    run(**vars(ap.parse_args()))
