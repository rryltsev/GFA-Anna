"""Verify R9 scalar calibration and separate between- and within-system errors."""
from pathlib import Path
from collections import defaultdict
from statistics import fmean,median
from math import isfinite,sqrt
import csv,hashlib,sys,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from lad import weights,train_hash,controls,certificate,solve
SHA={'constants':'F7863F0061F64E4D5AC644C79805E705B668724D4B14A77C85493E6A9B26EC6E',
     'coefficients':'3365EC59311ECC415FD29851DB8582A6C0F529F362593957384DFDE80A8A2E6C'}
MODES=('strict','blocked')
EXTRA={'WeightedMedian':'weighted_mid','WeightedMean':'weighted_mean'}
FOCUS=('H','delta','W14_margin','negP','B_delta_Hmix','D05_Ward','RF','RF_base','Median','W','minus3')
PAIRS=(('delta','H'),('delta','W14_margin'),('H','W14_margin'),('H','D05_Ward'),('H','RF'),('H','Median'),('H','negP'),('H','B_delta_Hmix'))
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def check(x,why):
    if not x:raise ValueError(why)
def same(a,b):
    if b is None:
        check(a in (None,''),a)
        return
    a=float(a);b=float(b)
    check(isfinite(a) and isfinite(b) and abs(a-b)<=2e-10+1e-12*abs(b),(a,b))
def avg(values):
    z=[x for x in values if x is not None]
    return fmean(z) if z else None

def diagnostics(y,p,const):
    mu=fmean(p)
    err=[x-z for x,z in zip(p,y)]
    bias=fmean(err);mae=fmean(map(abs,err))
    mse=fmean(e*e for e in err)
    within=fmean((e-bias)**2 for e in err)
    same(mse,within+bias*bias)
    flat=fmean(abs(mu-z) for z in y)
    shuffled=fmean(abs(x-z) for x in p for z in y)
    # Verify the expectation under random assignment via all cyclic shifts.
    same(shuffled,fmean(fmean(abs(p[(j+i)%len(p)]-z) for j,z in enumerate(y)) for i in range(len(p))))
    base=fmean(abs(const-z) for z in y)
    same(base-mae,(base-flat)+(flat-mae))
    return dict(mae=mae,rmse=sqrt(mse),bias=bias,mae5=avg(abs(e) for e,z in zip(err,y) if z>=5),
                mean_prediction=mu,mean_observed=fmean(y),mse=mse,level_mse=bias*bias,within_mse=within,
                baseline_mae=base,flat_mae=flat,shuffled_mae=shuffled,gain=base-mae,
                level_gain=base-flat,within_gain=flat-mae,assignment_gain=shuffled-mae)
def main(root,out,verify,refit):
    sys.path[:0]=[str(root),str(root/'ward/fourth/src')]
    from spatial.run import interval,make_csv,eps
    from verify_metrics import ranking
    labels=read(root/'results/labels.csv')
    lab={r['obs_id']:r for r in labels}
    ids=defaultdict(list);src={}
    for i,r in lab.items():
        s=r['system'];ids[s].append(i);src[s]=r['source_group']
    systems=sorted(ids);sources=sorted(set(src.values()))
    check((len(labels),len(lab),len(systems),len(sources))==(120,120,9,7),'panel')
    check(all(len({lab[i]['series_id'] for i in ids[s]})==1 for s in systems),'series')
    folder=root/'all_rounds'
    ref={(r['variant'],r['model_id'],r['obs_id']):r for r in read(folder/'predictions.csv')}
    summary={(r['variant'],r['model_id']):r for r in read(folder/'summary.csv')}
    archive={(r['variant'],r['model_id'],r['system']):r for r in read(folder/'by_system.csv')}
    folds={r['fold']:r for r in read(root/'seeds/splits.csv')}
    for name,h in SHA.items():
        check(hashlib.sha256((HERE/(name+'.csv')).read_bytes()).hexdigest().upper()==h,name)
    constants={r['fold']:r for r in read(HERE/'constants.csv')}
    fits={(r['fold'],r['model']):r for r in read(HERE/'coefficients.csv')}
    scalar=sorted(m for f,m in fits if f=='blocked')
    check(len(scalar)==28 and len(fits)==281 and len(constants)==10,'coverage')
    n_pred=n_cert=n_solve=0
    for f,r in folds.items():
        c=constants[f]
        a=set(r['train_ids'].split());t=set(r['test_ids'].split())
        mode='blocked' if f=='blocked' else 'strict'
        check(not a&t and int(c['n_train'])==len(a)==int(r['n_train']),'training membership')
        check(t==(set(ids[f]) if f!='blocked' else set(lab)),f)
        if mode=='strict':
            train=[z for z in labels if z['obs_id'] in a]
            check(len(train)==len(a) and train_hash(train)==c['train_hash'],f)
            for k in ('obs_id','source_group','system','key','series_id'):
                check(not {z[k] for z in train}&{lab[i][k] for i in t},(f,k))
            y=[float(z['low']) for z in train];w=weights(train)
            for k,v in controls(y,w).items():same(c[k],v)
        for i in t:same(c['median'],ref[mode,'Median',i]['pred_mm'])
        active=scalar+(['W14_gamma'] if f=='Mg-Yb-Zn' else [])
        for m in active:
            coef=fits[f,m]
            check(coef['train_hash']==c['train_hash'] and coef['variant']==mode,(f,m))
            intercept,slope=map(float,(coef['a'],coef['b']))
            check(slope>=0 and (slope==0)==bool(int(coef['zero'])),(f,m))
            check(float(coef['train_loss'])<=float(c['constant_loss'])+1e-9,(f,m))
            if mode=='strict':
                x=[float(ref['strict',m,z['obs_id']]['score']) for z in train]
                same(coef['xmin'],min(x));same(coef['xmax'],max(x))
                for k,v in certificate(x,y,w,intercept,slope).items():same(coef[k],v)
                n_cert+=1
                if refit:
                    aa,bb=solve(x,y,w)
                    same(aa,intercept);same(bb,slope)
                    n_solve+=1
            valid=0
            for i in t:
                z=ref[mode,m,i]
                check(z['fold']==f and z['train_hash']==c['train_hash'] and z['n_train']==c['n_train'],(f,m,i))
                if not z['score']:
                    check(m=='W14_gamma' and not z['pred_mm'],i)
                    continue
                same(z['pred_mm'],intercept+slope*float(z['score']))
                valid+=1
            check(valid==int(coef['n_valid']) and len(t)==int(coef['n_test']),m)
            n_pred+=valid
    check((n_pred,n_cert)==(6732,253),'predictions')
    tab=defaultdict(list)
    def units(d,weight):
        if weight=='system':return d
        return {g:avg(d[s] for s in systems if src[s]==g) for g in sources}
    for mode in MODES:
        for m in scalar:
            records=[r for (f,k),r in fits.items() if k==m and r['variant']==mode]
            check(len(records)==(9 if mode=='strict' else 1),m)
            b=[float(r['b']) for r in records]
            first={r['train_hash']:r for r in records}
            track=[]
            for s in systems:
                r=fits[s if mode=='strict' else 'blocked',m]
                test=ids[s]
                y=[float(lab[i]['low']) for i in test]
                x=[float(ref[mode,m,i]['score']) for i in test]
                mm=[float(ref[mode,m,i]['pred_mm']) for i in test]
                before=ranking(y,x,eps(m))[0];after=ranking(y,mm,1e-9)[0]
                same(before['C'],archive[mode,m,s]['C'])
                if float(r['b'])==0:same(after['C'],.5)
                low,high=float(r['xmin']),float(r['xmax'])
                score=dict(C=before['C'],C_mm=after['C'],hit2=before['hit2'],hit2_mm=after['hit2'],
                           n_outside=sum(z<low-1e-12 or z>high+1e-12 for z in x),negative=sum(z<0 for z in mm))
                tab['ranks'].append(dict(variant=mode,model=m,system=s,zero=r['zero'],**score))
                track.append(score)
            z={k:(sum(v[k] for v in track) if k in ('n_outside','negative') else fmean(v[k] for v in track)) for k in track[0]}
            same(z['C'],summary[mode,m]['C']);same(z['hit2'],summary[mode,m]['hit2'])
            tab['slopes'].append(dict(variant=mode,model=m,n_folds=len(b),zero=sum(v==0 for v in b),
                         n_unique_train=len(first),zero_unique=sum(int(r['zero']) for r in first.values()),
                         b_min=min(b),b_median=median(b),b_max=max(b),**z))
        models=sorted(m for (v,m),r in summary.items() if v==mode and r['full']=='True' and r['mae'])
        check(len(models)==(73 if mode=='strict' else 71),mode)
        for m in [*models,*EXTRA]:
            d={}
            for s in systems:
                c=constants[s if mode=='strict' else 'blocked']
                y=[float(lab[i]['low']) for i in ids[s]]
                p=[float(c[EXTRA[m]]) if m in EXTRA else float(ref[mode,m,i]['pred_mm']) for i in ids[s]]
                check(all(map(isfinite,p)),m)
                d[s]=diagnostics(y,p,float(c['weighted_mid']))
                if m not in EXTRA:
                    for k in ('mae','bias','rmse','mae5'):same(archive[mode,m,s][k],d[s][k])
                tab['by_system'].append(dict(variant=mode,model=m,system=s,source=src[s],negative=sum(x<0 for x in p),**d[s]))
            for weight in ('system','source'):
                vals={k:units({s:d[s][k] for s in systems},weight) for k in d[systems[0]]}
                agg={k:avg(z.values()) for k,z in vals.items()}
                same(agg['mse'],agg['level_mse']+agg['within_mse'])
                same(agg['gain'],agg['level_gain']+agg['within_gain'])
                if weight=='system' and m not in EXTRA:
                    for k in ('mae','bias','rmse','mae5'):same(summary[mode,m][k],agg[k])
                meta=dict(variant=mode,model=m,weight=weight)
                tab['summary'].append(dict(**meta,**agg,level_share=agg['level_mse']/agg['mse']))
                if m not in FOCUS:continue
                for k in ('gain','level_gain','within_gain','assignment_gain'):
                    x=list(vals[k].values())
                    lo,hi=interval(tuple(sorted(x)))
                    omit=[fmean(x[:j]+x[j+1:]) for j in range(len(x))]
                    tab['stability'].append(dict(**meta,metric=k,mean=agg[k],n=len(x),
                                wins=sum(v>1e-12 for v in x),ties=sum(abs(v)<=1e-12 for v in x),
                                losses=sum(v< -1e-12 for v in x),lo=lo,hi=hi,omit_min=min(omit),omit_max=max(omit)))
    per={(r['variant'],r['model'],r['system']):r for r in tab['by_system']}
    for mode in MODES:
        for left,right in PAIRS:
            for weight in ('system','source'):
                balance={}
                for k in ('gain','level_gain','within_gain','assignment_gain'):
                    z=units({s:per[mode,left,s][k]-per[mode,right,s][k] for s in systems},weight)
                    x=list(z.values())
                    balance[k]=fmean(x)
                    lo,hi=interval(tuple(sorted(x)))
                    omit=[fmean(x[:j]+x[j+1:]) for j in range(len(x))]
                    tab['paired'].append(dict(variant=mode,left=left,right=right,weight=weight,metric=k,mean=balance[k],
                       wins=sum(v>1e-12 for v in x),ties=sum(abs(v)<=1e-12 for v in x),
                       losses=sum(v< -1e-12 for v in x),lo=lo,hi=hi,omit_min=min(omit),omit_max=max(omit)))
                same(balance['gain'],balance['level_gain']+balance['within_gain'])
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for k,rows in tab.items():make_csv(out/(k+'.csv'),rows,verify)
    print('OK | calibration |',n_pred,'mm values,',n_cert,'strict certificates,',n_solve,'refits', {k:len(z) for k,z in tab.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',action='store_true',dest='verify')
    ap.add_argument('--refit',action='store_true')
    main(**vars(ap.parse_args()))
