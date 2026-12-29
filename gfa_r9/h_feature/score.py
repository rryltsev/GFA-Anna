"""Recompute paired H contrasts from published log forecasts. Standard library only."""
import argparse,sys,math,statistics as st,hashlib
from collections import defaultdict
from pathlib import Path
HERE=Path(__file__).resolve().parent
MODELS=('RF_base','RF_BP','RF_BPH','RF_BPW','RF_BPfixed','RF_BPpad','RF_BPmin')
ORIG=(20261228,20261229,20261230)
NEW=tuple(range(20261601,20261631))
TRIPLES=[NEW[i:i+3] for i in range(0,len(NEW),3)]
KEYS=('C','hit2','best2','mae')

def main(root,inputs,out,verify):
    sys.path[:0]=[str(root/'ward/fourth/src'),str(root)]
    from verify_metrics import ranking
    from spatial.run import interval,make_csv,xyz
    from unified.random_features.score import read,same,ensure,results,stats
    for name,sha in [('design','ffc8fd17d2f35286dbcd1fc725d2ea2b60c2d978fb273d0df8e2bba4a26640da'),
                     ('ranks','99696d8839a3bca402f7d06ce89480fd7545bf0633c6627fb3036306337bfbe3'),
                     ('strict','464de993eb04b3456afee72f0d956dfc2520de0040cd889935e1c9db5f4249d5'),
                     ('blocked','f68e362de05dfb44544093f66a85cbdaae987f36761914979bef399e84e6c4a8')]:
        ensure(hashlib.sha256((inputs/(name+'.csv')).read_bytes()).hexdigest()==sha,name)
    lab=read(root/'results/labels.csv')
    label={r['obs_id']:r for r in lab}
    systems=sorted({r['system'] for r in lab})
    obs={s:[i for i in label if label[i]['system']==s] for s in systems}
    src={s:label[obs[s][0]]['source_group'] for s in systems}
    sources=sorted(set(src.values()))
    ensure((len(label),len(systems),len(sources))==(120,9,7),'panel')
    ensure(all(len({label[i]['series_id'] for i in obs[s]})==1 for s in systems),'series')
    ref={(r['variant'],r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv')}
    summary={(r['variant'],r['model_id']):r for r in read(root/'all_rounds/summary.csv')}
    centres={(r['system'],r['model_id'],int(r['center'])):xyz(r) for r in read(root/'spatial/inputs/centres.csv')}
    design=read(inputs/'design.csv')
    ranks={r['system']:[int(r[f'rank{j}']) for j in (1,2,3)] for r in read(inputs/'ranks.csv')}
    ensure([r['obs_id'] for r in design]==list(label),'order')
    for row in design:
        i=row['obs_id']
        r=label[i]
        ensure(all(math.isfinite(float(x)) for k,x in row.items() if k!='obs_id'),i)
        for k,m in [('B','B_delta_Hmix'),('negP','negP')]:
            same(row[k],ref['strict',m,i]['raw_score'])
        for k in ('H','W','fixed'):
            idx=ranks[r['system']]
            ensure(sorted(idx)==[0,1,2],i)
            pair=[centres[r['system'],k,j] for j in (1,2)] if k!='fixed' else [[c[j] for j in idx] for c in [(.3,.15,.55),(.55,.15,.3)]]
            dist=[50*sum(abs(a-b) for a,b in zip(c,xyz(r))) for c in pair]
            for j,x in enumerate([*dist,min(dist)],1):same(row[f'd{k}{j}'],x)
            if k!='fixed':same(-min(dist),ref['strict',k,i]['raw_score'])
    tab=defaultdict(list)
    def aggregate(z,weight):
        if weight=='system':return z
        return {g:st.fmean(z[s] for s in systems if src[s]==g) for g in sources}
    configs=[('original',0,ORIG)]+[('triple',j,t) for j,t in enumerate(TRIPLES,1)]+[('single',s,(s,)) for s in NEW]
    for v in ('strict','blocked'):
        raw=read(inputs/(v+'.csv'))
        p={(int(r['seed']),r['obs_id']):r for r in raw}
        ensure(len(raw)==len(p)==33*len(label) and list(raw[0])==['seed','obs_id',*MODELS],v)
        avg={}
        by={}
        for m in MODELS:
            for kind,j,states in configs:
                meta=dict(variant=v,model=m,kind=kind,rep=j,states=' '.join(map(str,states)))
                mm={i:10.**st.fmean(float(p[s,i][m]) for s in states) for i in label}
                ensure(all(x>0 and math.isfinite(x) for x in mm.values()),meta)
                if kind=='original' and m in MODELS[:5]:
                    for i,x in mm.items():same(x,ref[v,m,i]['pred_mm'])
                for s in systems:
                    y=[float(label[i]['low']) for i in obs[s]]
                    z=results(y,[mm[i] for i in obs[s]],ranking)
                    by[m,kind,j,s]=z
                    if kind!='single':tab['by_system'].append(dict(**meta,system=s,source=src[s],**z))
                for unit in ('system','source'):
                    vals={k:st.fmean(aggregate({s:by[m,kind,j,s][k] for s in systems},unit).values()) for k in KEYS}
                    avg[m,kind,j,unit]=vals
                    tab['runs'].append(dict(**meta,weight=unit,**vals))
                    if kind=='original' and unit=='system' and m in MODELS[:5]:
                        for k,z in vals.items():same(z,summary[v,m][k])
        for m in MODELS:
            for unit in ('system','source'):
                for kind,n in [('triple',range(1,11)),('single',NEW)]:
                    for k in KEYS:
                        meta=dict(variant=v,weight=unit,kind=kind,metric=k)
                        vals=[avg[m,kind,j,unit][k] for j in n]
                        tab['summary'].append(dict(**meta,model=m,original=avg[m,'original',0,unit][k],**stats(vals)))
                        if m=='RF_BPH':continue
                        sign=-1 if k=='mae' else 1
                        diff=[sign*(avg['RF_BPH',kind,j,unit][k]-x) for x,j in zip(vals,n)]
                        row=dict(**meta,reference=m,original=sign*(avg['RF_BPH','original',0,unit][k]-avg[m,'original',0,unit][k]),
                                 wins=sum(x>1e-12 for x in diff),ties=sum(abs(x)<=1e-12 for x in diff),
                                 losses=sum(x< -1e-12 for x in diff),**stats(diff))
                        tab['paired'].append(row)
                        if kind!='triple':continue
                        delta={s:st.fmean(sign*(by['RF_BPH',kind,j,s][k]-by[m,kind,j,s][k]) for j in n) for s in systems}
                        d=aggregate(delta,unit)
                        same(st.fmean(d.values()),row['mean'])
                        lo,hi=interval(tuple(sorted(d.values())))
                        tab['clusters'].append(dict(**meta,reference=m,gain=row['mean'],n_units=len(d),lo=lo,hi=hi))
                        for g,x in d.items():
                            tab['contributions'].append(dict(**meta,reference=m,group=g,gain=x))
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for name,rows in tab.items():make_csv(out/(name+'.csv'),rows,verify)
    print('OK | H as RF input |', {k:len(z) for k,z in tab.items()})

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--inputs',type=Path,default=HERE)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',action='store_true',dest='verify')
    main(**vars(ap.parse_args()))
