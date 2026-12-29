"""Verify all matched fits and reproduce the size, source and label comparisons offline."""
from pathlib import Path
import sys,hashlib,argparse,math
from collections import defaultdict
from statistics import fmean,stdev
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from protocol import read,STATES,REPS,FIXED,REPEATED,protocol
SHA={'blocked':'D9844F9E40C730F94AC77B8CD804EC541CAFCEF20C404CC497F5EF5A9F8C679F',
     'sensitivity':'04EC5FCF156DF71E7F37684C08D11059CE41A6BC8480FAC22DA26DE46629F322',
     'splits':'2374B70402314AABF6B57BE8966B1B7A8225A27F913904A3FC37853085EC2101',
     'strict':'B9C2069879852C69C3A1827C540E439AF811E904D4F61427F435FC7B86995EA6',
     'ward':'6C11FFA80106C008B59881B14DD70B819086F72259941A099CDD0C90C054329C'}
MODELS=('D05_Ward','RF_base','RF_BPH','H','Median')
KEYS=('C','hit2','best2','mae')
PAIRS=(('blocked','strict'),('strict41','strict'),('blocked','strict41'),('strict35','strict41'),
       ('blocked35','strict35'),('blocked35','blocked'),('keep_Cu35','blocked35'),
       ('drop_Cu35','keep_Cu35'),('drop_Cu35','drop_La35'),('drop_Cu35','blocked'),
       ('clip_Cu41','blocked'),('drop_Cu35','strict35'))
def group(r):return r['case'],int(r['rep']),r['fold']
def repeats(name):return REPS if name in REPEATED else (0,)
def spread(x):
    return dict(n=len(x),mean=fmean(x),sd=stdev(x) if len(x)>1 else None,minimum=min(x),maximum=max(x))

def main(root,inputs,out,verify):
    sys.path[:0]=[str(root),str(root/'ward/fourth/src')]
    from spatial.run import interval,make_csv,check
    from unified.random_features.score import same,results
    from verify_metrics import ranking
    for name,sha in SHA.items():
        check(hashlib.sha256((inputs/(name+'.csv')).read_bytes()).hexdigest().upper()==sha,name)
    tables=defaultdict(list)
    labels={r['obs_id']:r for r in read(root/'results/labels.csv')}
    systems=sorted({r['system'] for r in labels.values()})
    ids={s:[i for i in labels if labels[i]['system']==s] for s in systems}
    src={s:labels[ids[s][0]]['source_group'] for s in systems}
    sources=sorted(set(src.values()))
    check((len(labels),len(systems),len(sources))==(120,9,7),'R9')
    def unit(z,weight):
        if weight=='system':return z
        return {g:fmean(z[s] for s in systems if src[s]==g) for g in sources}
    def contrast(a,b,k,weight):
        first,second=unit(a,weight),unit(b,weight)
        d=[(first[s]-second[s])*(-1 if k=='mae' else 1) for s in first]
        lo,hi=interval(tuple(sorted(d))) if weight=='source' else (None,None)
        return dict(left=fmean(first.values()),right=fmean(second.values()),gain=fmean(d),
                    wins=sum(x>1e-12 for x in d),ties=sum(abs(x)<=1e-12 for x in d),
                    losses=sum(x< -1e-12 for x in d),source_lo=lo,source_hi=hi)
    summ={(r['variant'],r['model_id']):r for r in read(root/'all_rounds/summary.csv')}
    ref={(r['variant'],r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv')}
    bysys={(r['variant'],r['model_id'],r['system']):r for r in read(root/'all_rounds/by_system.csv')}
    common=sorted({m for v,m in summ if v=='strict'}&{m for v,m in summ if v=='blocked'})
    check(len(common)==74,'coverage')
    for m in common:
        for v in ('strict','blocked'):
            check(summ[v,m]['full']=='True' and all(ref[v,m,i]['status']=='ok' for i in labels),(v,m))
        for k in KEYS:
            if not summ['strict',m][k]:
                check(k=='mae' and not summ['blocked',m][k],m)
                continue
            a,b=[{s:float(bysys[v,m,s][k]) for s in systems} for v in ('blocked','strict')]
            same(fmean(a.values()),summ['blocked',m][k])
            same(fmean(b.values()),summ['strict',m][k])
            for weight in ('system','source'):
                tables['original'].append(dict(model=m,metric=k,weight=weight,**contrast(a,b,k,weight)))
    logs=read(inputs/'splits.csv')
    saved={group(r):r for r in logs}
    check(len(saved)==len(logs)==413,'fits')
    def tr(name):return set(saved[name,0,'blocked']['train_ids'].split())
    cu=tr('blocked')-tr('drop_Cu35')
    la=tr('blocked')-tr('drop_La35')
    expect={}
    for name,rep,f,a,b in protocol(root,cu,la):
        r=saved[name,rep,f]
        check(r['train_ids'].split()==a and int(r['n'])==len(a),group(r))
        if f!='blocked':
            check(set(b)==set(ids[f]) and all(labels[i]['source_group']!=src[f] for i in a),f)
            check(len({labels[i]['system'] for i in a})==int(r['n_systems']),f)
            check(len({labels[i]['source_group'] for i in a})==int(r['n_sources']),f)
            high=sum(float(labels[i]['low'])>=5 for i in a)
        else:
            check(set(b)==set(labels) and not set(a)&set(labels),name)
            high=0 if name=='clip_Cu41' else len(cu&set(a))
        check(int(r['n_ge5'])==high,name)
        for i in b:expect[name,rep,i]=f
    check(len(expect)==120*(len(REPEATED)*len(REPS)+len(FIXED)),'rows')
    rows=read(inputs/'strict.csv')+read(inputs/'blocked.csv')
    controls={(r['case'],int(r['rep']),r['obs_id']):r for r in rows}
    check(len(controls)==len(rows) and {k:r['fold'] for k,r in controls.items()}==expect,'controls')
    ward=defaultdict(dict)
    for r in read(inputs/'ward.csv'):
        key=(r['case'],int(r['rep']),r['obs_id'])
        seed=int(r['seed'])
        check(r['fold']==expect[key] and seed not in ward[key],key)
        ward[key][seed]=float(r['mm'])
    check(set(ward)==set(expect) and all(set(x)==set(STATES) for x in ward.values()),'ward')
    values={}
    for name in FIXED+REPEATED:
        for rep in repeats(name):
            for m in MODELS:
                p={i:fmean(ward[name,rep,i].values()) if m=='D05_Ward' else float(controls[name,rep,i][m]) for i in labels}
                check(all(math.isfinite(v) for v in p.values()),name)
                if name in ('strict','blocked'):
                    for i,x in p.items():same(x,ref[name,m,i]['pred_mm'])
                for s in systems:
                    test=ids[s]
                    y=[float(labels[i]['low']) for i in test]
                    mm=[p[i] for i in test]
                    rank=[float(ref['strict','H',i]['score']) for i in test] if m=='H' else mm
                    scores=results(y,rank,ranking)
                    scores.update(mae=fmean(abs(x-z) for x,z in zip(mm,y)),bias=fmean(mm)-fmean(y),
                                  tp=sum(x>=5 and z>=5 for x,z in zip(mm,y)),fp=sum(x>=5 and z<5 for x,z in zip(mm,y)))
                    if name in ('strict','blocked'):
                        for k in (*KEYS,'bias'):same(scores[k],bysys[name,m,s][k])
                    values[name,rep,m,s]=scores
                    tables['by_system'].append(dict(case=name,rep=rep,model=m,system=s,**scores))
                for weight in ('system','source'):
                    z={k:fmean(unit({s:values[name,rep,m,s][k] for s in systems},weight).values()) for k in (*KEYS,'bias')}
                    counts={k:sum(values[name,rep,m,s][k] for s in systems) for k in ('tp','fp')}
                    tables['runs'].append(dict(case=name,rep=rep,model=m,weight=weight,**z,**counts))
    for m in MODELS:
        for k in KEYS:
            def per(name,j):
                return {s:values[name,j if name in REPEATED else 0,m,s][k] for s in systems}
            mean={name:{s:fmean(per(name,j)[s] for j in repeats(name)) for s in systems} for name in FIXED+REPEATED}
            for weight in ('system','source'):
                for name in FIXED+REPEATED:
                    x=[fmean(unit(per(name,j),weight).values()) for j in repeats(name)]
                    tables['summary'].append(dict(model=m,case=name,weight=weight,metric=k,**spread(x)))
                changes={}
                for a,b in PAIRS:
                    js=REPS if a in REPEATED or b in REPEATED else (0,)
                    d=contrast(mean[a],mean[b],k,weight)
                    v=[(-1 if k=='mae' else 1)*(fmean(unit(per(a,j),weight).values())-fmean(unit(per(b,j),weight).values())) for j in js]
                    same(d['gain'],fmean(v))
                    changes[a,b]=d['gain']
                    tables['contrasts'].append(dict(model=m,metric=k,weight=weight,case_left=a,case_right=b,
                                                   **d,n_runs=len(js),min_run=min(v),max_run=max(v)))
                    if weight=='system':
                        for s in systems:
                            x=(mean[a][s]-mean[b][s])*(-1 if k=='mae' else 1)
                            tables['contributions'].append(dict(model=m,metric=k,case_left=a,case_right=b,system=s,source=src[s],gain=x))
                same(changes['blocked','strict'],changes['blocked','strict41']+changes['strict41','strict'])
    alt=read(inputs/'sensitivity.csv')
    ext={(r['case'],int(r['seed']),r['obs_id']):float(r['mm']) for r in alt}
    check(len(alt)==len(ext)==4*30*120 and all(r['fold']=='blocked' for r in alt),'sensitivity')
    ref_seed={(int(r['seed']),r['obs_id']):float(r['score']) for r in read(root/'seeds/ward_predictions.csv') if r['variant']=='blocked'}
    for seed in range(20261301,20261331):
        for i in labels:same(ext['blocked',seed,i],ref_seed[seed,i])
    for start in range(20261301,20261331,3):
        states=range(start,start+3)
        for case in ('blocked','drop_Cu35','drop_La35','clip_Cu41'):
            z={i:fmean(ext[case,j,i] for j in states) for i in labels}
            per_system=[]
            for s in systems:
                y=[float(labels[i]['low']) for i in ids[s]]
                mm=[z[i] for i in ids[s]]
                sc=results(y,mm,ranking)
                per_system.append(dict(**sc,bias=fmean(mm)-fmean(y)))
            high=[i for i in labels if z[i]>=5]
            tp=sum(float(labels[i]['low'])>=5 for i in high)
            tables['sensitivity'].append(dict(case=case,states=' '.join(map(str,states)),
                      **{k:fmean(s[k] for s in per_system) for k in (*KEYS,'bias')},tp=tp,fp=len(high)-tp))
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for name,rows in tables.items():make_csv(out/(name+'.csv'),rows,verify)
    print('OK | matched R9 |',len(expect),'prediction sets', {k:len(v) for k,v in tables.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--inputs',type=Path,default=HERE)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',action='store_true',dest='verify')
    main(**vars(ap.parse_args()))
