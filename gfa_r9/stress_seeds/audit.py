"""Paired seed sensitivity across 13 strict R9 masks. Standard library, Python 3.10+."""
import argparse,hashlib,sys,math
from collections import defaultdict
from statistics import fmean,pstdev
from pathlib import Path
HERE=Path(__file__).resolve().parent
OLD=(20261228,20261229,20261230)
MODES=('fixed','scenario')
def sign(x):return (x>1e-10)-(x< -1e-10)
def check_value(x,v):
    if not abs(x-float(v))<=1e-10:raise ValueError((x,v))

def run(root,check):
    if not __debug__:raise RuntimeError('Enable assertions')
    root=root.resolve()
    sys.path[:0]=[str(root),str(root/'stress')]
    from panels import folds,labels,read
    from spatial.run import make_csv
    from triples.run import evaluate,quantile,DIRECTION,TRIPLES,SEEDS,DISJOINT
    from ward.fourth.src.verify_metrics import ranking
    dest=HERE/'tables'
    if not check:dest.mkdir(exist_ok=True)
    def emit(name,rows):make_csv(dest/(name+'.csv'),rows,check)
    files=[HERE/'ward.csv',root/'stress/inputs/refits.csv',root/'seeds/gfa_predictions.csv',root/'seeds/groups.csv']
    emit('digests',[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()) for f in files])
    groups={tuple(map(int,r['seeds'].split())):r['model_id'] for r in read(root/'seeds/groups.csv') if r['group']=='triple'}
    assert groups==DISJOINT and len(groups)==10 and len(TRIPLES)==4060
    d=labels(root)
    panel=defaultdict(dict)
    training={}
    for c,s,tr,te in folds(root):
        panel[c][s]=sorted(te)
        training[c,s]=tuple(sorted(tr))
    assert len(panel)==13 and len(set(training.values()))==76 and len(training)==110
    raw={}
    for r in read(HERE/'ward.csv'):
        j=r['case'],r['obs_id']
        assert j not in raw
        raw[j]={k:float(r[str(k)]) for k in SEEDS}
        assert all(math.isfinite(z) and z>0 for z in raw[j].values())
    assert len(raw)==1412 and set(raw)=={(c,i) for c,blocks in panel.items() for sub in blocks.values() for i in sub}
    ref=read(root/'stress/inputs/refits.csv')
    assert len(ref)==len(raw)
    for r in ref:
        raw[r['case'],r['obs_id']].update({k:float(r['Ward_'+str(k)]) for k in OLD})
    same={}
    for (c,i),row in raw.items():
        assert len(row)==33
        key=training[c,d[i]['system']],i
        assert same.setdefault(key,row)==row
    controls=[r for r in read(root/'seeds/ward_predictions.csv') if r['variant']=='strict' and int(r['seed']) in SEEDS]
    assert len(controls)==3600 and all(raw['all',r['obs_id']][int(r['seed'])]==float(r['score']) for r in controls)
    original={(r['case'],r['model_id'],r['mode']):r for r in read(root/'stress/tables/summary.csv')
              if r['variant']=='strict' and r['model_id'] in ('H','D05_Ward')}
    singles={(r['model_id']):r for r in read(root/'seeds/metrics.csv') if r['variant']=='strict'}
    previous={tuple(int(r['seed'+str(j)]) for j in (1,2,3)):r for r in read(root/'triples/all.csv')}
    summary=[];detail=[];system=[];checks=[]
    flip={k:dict.fromkeys(TRIPLES,0) for k in DIRECTION}
    for c,blocks in panel.items():
        ids=sorted(i for sub in blocks.values() for i in sub)
        pos={i:j for j,i in enumerate(ids)}
        y=[float(d[i]['low']) for i in ids]
        tests=[]
        for s,sub in blocks.items():
            ix=[pos[i] for i in sub]
            pairs=[(i,j) for i in ix for j in ix if y[i]<y[j]]
            tests.append((ix,pairs,max(y[i] for i in ix)))
        assert sum(len(x[1]) for x in tests)==int(original[c,'H','fixed']['pairs'])
        h={mode:{k:float(original[c,'H',mode][k]) for k in DIRECTION} for mode in MODES}
        results={}
        for mode in MODES:
            source='all' if mode=='fixed' else c
            matrix={k:[raw[source,i][k] for i in ids] for k in (*OLD,*SEEDS)}
            def mean(sub):return [fmean(t) for t in zip(*(matrix[k] for k in sub))]
            baseline=mean(OLD)
            aggregate=mean(SEEDS)
            a={'original':evaluate(y,tests,baseline),'mean30':evaluate(y,tests,aggregate)}
            for k in DIRECTION:check_value(a['original'][k],original[c,'D05_Ward',mode][k])
            sums=[0.]*len(ids)
            for t in TRIPLES:
                p,q,r=(matrix[k] for k in t)
                scores=[(x+u+v)/3 for x,u,v in zip(p,q,r)]
                for j,x in enumerate(scores):sums[j]+=x
                a[t]=evaluate(y,tests,scores)
                if c=='all':
                    for k in DIRECTION:check_value(a[t][k],previous[t]['strict_'+k])
            error=max(abs(v/4060-x) for v,x in zip(sums,aggregate))
            assert error<1e-12
            checks.append(dict(case=c,mode=mode,n=len(ids),systems=len(blocks),pairs=sum(len(v) for _,v,_ in tests),
                               max_mean_error_lt_1e_minus12=error<1e-12))
            for t,name in [('original','original'),('mean30','mean30'),*groups.items()]:
                if c=='all' and t in groups:
                    for k in DIRECTION:check_value(a[t][k],singles[name][k])
                detail.append(dict(case=c,mode=mode,group=name,**a[t]))
                p=baseline if t=='original' else aggregate if t=='mean30' else mean(t)
                other=[]
                for s,sub in blocks.items():
                    yy=[y[pos[i]] for i in sub]
                    xx=[p[pos[i]] for i in sub]
                    v=ranking(yy,xx,1e-9)[0]
                    row=dict(case=c,mode=mode,group=name,system=s,C=v['C'],hit2=v['hit2'],
                             mae=fmean(abs(x-z) for x,z in zip(xx,yy)),regret2=v['regret2'])
                    other.append(row)
                    if name in ('original','mean30'):system.append(row)
                for k in DIRECTION:check_value(a[t][k],fmean(row[k] for row in other))
            results[mode]=a
        for k,direction in DIRECTION.items():
            fixed,refit=[results[mode] for mode in MODES]
            def change(t):return refit[t][k]-fixed[t][k]
            def adv(mode,t):return sign(direction*(results[mode][t][k]-h[mode][k]))
            def flips(t):return int(adv('fixed',t)*adv('scenario',t)==-1)
            for t in TRIPLES:flip[k][t]+=flips(t)
            v=sorted(change(t) for t in TRIPLES)
            a=change('original')
            if c=='all':assert v[0]==v[-1]==0
            row=dict(case=c,metric=k,n_triples=len(v),H_fixed=h['fixed'][k],H_refit=h['scenario'][k],
                  original_fixed=fixed['original'][k],original_refit=refit['original'][k],original_change=a,
                  mean30_fixed=fixed['mean30'][k],mean30_refit=refit['mean30'][k],mean30_change=change('mean30'),
                  fixed_mean=fmean(fixed[t][k] for t in TRIPLES),refit_mean=fmean(refit[t][k] for t in TRIPLES),
                  change_mean=fmean(v),change_sd=pstdev(v),p05=quantile(v,.05),median=quantile(v,.5),p95=quantile(v,.95),
                  decrease=sum(sign(x)<0 for x in v),equal=sum(sign(x)==0 for x in v),increase=sum(sign(x)>0 for x in v),
                  at_or_below_original=sum(sign(x-a)<=0 for x in v),at_or_above_original=sum(sign(x-a)>=0 for x in v),
                  wins_fixed=sum(adv('fixed',t)>0 for t in TRIPLES),wins_refit=sum(adv('scenario',t)>0 for t in TRIPLES),
                  flips_vs_H=sum(flips(t) for t in TRIPLES),original_flip=flips('original'),mean30_flip=flips('mean30'),
                  disjoint10_change=fmean(change(t) for t in groups),disjoint10_sd=pstdev(change(t) for t in groups),
                  disjoint10_flips=sum(flips(t) for t in groups))
            assert row['increase']+row['decrease']+row['equal']==4060
            check_value(row['change_mean'],row['refit_mean']-row['fixed_mean'])
            summary.append(row)
    counts=[]
    for k in DIRECTION:
        for n in range(13):
            counts.append(dict(metric=k,flips_in_12=n,triples=sum(x==n for x in flip[k].values()),
                               disjoint10=sum(flip[k][t]==n for t in groups)))
        assert sum(flip[k].values())==sum(r['flips_vs_H'] for r in summary if r['metric']==k)
    assert len(summary)==52 and len(detail)==312 and len(system)==440
    emit('summary',summary)
    emit('groups',detail)
    emit('flips',counts)
    emit('systems',system)
    emit('checks',checks)
    print('Ward stress seeds: 13 masks, 4060 paired triplets each, 3600 seed controls, 312 group checks')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--check',action='store_true')
    run(**vars(ap.parse_args()))
