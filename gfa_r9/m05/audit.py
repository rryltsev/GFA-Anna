"""Re-fit all strict variants independently in the Python standard library and score both panels."""
from pathlib import Path
from statistics import fmean,median
from itertools import combinations
from hashlib import sha256
from math import log,exp,sqrt,fsum,isfinite
import argparse,sys,random
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from train import read,check,digest,split_check,FEATURES,ORDERS,FITS,METHODS
PIN={
'comparison':'4B78CEBED7F98870B1FA092E213FB23D415EFA82B8CE610B3133C7CAD612638B',
'features':'D68E2C2B411AE3AC6849333BA810583ED537D28ED93276A4196DDA2A1EFD3A7B',
'folds':'313DE8DD2557223D4309EB44B45452776E0F0C3CA93401C5F779F19C3EE79282',
'forecasts':'2795E061B341AFFFF4534EFA078FCCC79F925752E6044B13CE0954C421B6732A'}
def load(name):
    path=HERE/'inputs'/(name+'.csv')
    check(sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==PIN[name],name)
    return read(path)
def eq(a,b,tol=1e-9):
    check(abs(float(a)-float(b))<tol,(a,b))
def dot(a,b):return fsum(x*y for x,y in zip(a,b))
def predict(X,y,Z):
    # Train-only centering and population standard deviations.
    mu=list(map(fmean,zip(*X)))
    sd=[sqrt(fmean((x-m)**2 for x in col)) or 1. for m,col in zip(mu,zip(*X))]
    def scale(row):return [(x-m)/s for x,m,s in zip(row,mu,sd)]
    def kernel(a,b):
        return 2.19**2*(1+fsum((u-v)**2 for u,v in zip(a,b))/(2*.16*.89**2))**(-.16)
    v=list(map(scale,X))
    ly=list(map(log,y));base=fmean(ly)
    n=len(v);L=[];b=[]
    # Independent left-looking Cholesky factorization with a triangular solve.
    for i,u in enumerate(v):
        row=[]
        for j,t in enumerate(L):
            row.append((kernel(u,v[j])-dot(row,t))/t[j])
        diag=sqrt(kernel(u,u)+.01-dot(row,row))
        b.append((ly[i]-base-dot(row,b))/diag)
        row.append(diag)
        L.append(row)
    alpha=[0.]*n
    for i in reversed(range(n)):
        alpha[i]=(b[i]-fsum(L[j][i]*alpha[j] for j in range(i+1,n)))/L[i][i]
    return [exp(base+dot(alpha,[kernel(t,u) for t in v])) for u in map(scale,Z)]

def refit(lab,splits,folds,pred):
    features=load('features')
    data={(r['obs_id'],r['order']):[float(r[k]) for k in FEATURES] for r in features}
    check(len(data)==len(features)==720,'features')
    spans=[]
    for i in lab:
        for k in ORDERS:
            for a,b in zip(data[i,k],data[i,k[1]+k[0]+k[2]]):eq(a,b,1e-10)
            for a,b in zip(data[i,k][4:],data[i,'ABC'][4:]):eq(a,b,1e-10)
        data[i,'last4']=data[i,'ABC'][4:]
        data[i,'feature_mean']=list(map(fmean,zip(*(data[i,k] for k in ORDERS))))
        spans.append([max(v)-min(v) for v in zip(*(data[i,k] for k in ORDERS))])
    worst=0
    for s,r in splits.items():
        members=set(r['train_ids'].split())
        tr=[i for i in lab if i in members]
        te=r['test_ids'].split()
        random.Random(20261228).shuffle(te)
        if s=='blocked':
            check(set(te)==set(lab) and not tr and len(set(r['train_ids'].split()))==41,s)
            continue
        check({i for i,t in lab.items() if t['system']==s}==set(te),s)
        check(len(tr)==int(r['n_train']) and len(te)==int(r['n_test']),s)
        check(set(tr)=={i for i,t in lab.items() if t['source_group']!=lab[te[0]]['source_group']},s)
        split_check([lab[i] for i in tr],[lab[i] for i in te])
        check(digest([lab[i] for i in tr])==folds[s]['train_hash'],s)
        for key in FITS:
            new=predict([data[i,key] for i in tr],[float(lab[i]['low']) for i in tr],[data[i,key] for i in te])
            for i,a in zip(te,new):
                old=pred['strict',i][key]
                eq(a,old)
                worst=max(worst,abs(a-old))
    print('OK | 72 independent strict refits, max error %.3g mm'%worst)
    return [dict(feature=k,max_span=max(v),count_above_1e_minus9=sum(x>1e-9 for x in v))
            for k,v in zip(FEATURES,zip(*spans))]

def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    from m09.audit import scores
    lab={t['obs_id']:t for t in read(root/'results/labels.csv')}
    splits={r['fold']:r for r in read(root/'seeds/splits.csv')}
    folds={r['fold']:r for r in load('folds')}
    systems=sorted({r['system'] for r in lab.values()})
    check(len(lab)==120 and len(systems)==9 and set(folds)==set(splits)==set(systems+['blocked']),'panel')
    variants=('strict','blocked')
    forecast=load('forecasts')
    pred={(t['variant'],t['obs_id']):{k:float(t[k]) for k in METHODS} for t in forecast}
    check(len(forecast)==len(pred)==240,'coverage')
    spans=refit(lab,splits,folds,pred)
    saved={(t['variant'],t['obs_id'],t['model_id']):t for t in read(root/'all_rounds/predictions.csv')
           if t['model_id'] in ('M05_RQGPR','H','D05_Ward') and t['variant'] in variants}
    ref={(r['variant'],r['model_id'],r['system']):r for r in read(root/'all_rounds/by_system.csv')}
    ranges=[];spread=[];details=[];summary=[];contrast=[];omission=[];picks=[]
    groups=sorted({t['source_group'] for t in lab.values()})
    check(len(groups)==7,'sources')
    fields=['mae','C','hit2','best2','bias']
    def avg(block):return {k:fmean(r[k] for r in block) for k in fields}
    for mode in variants:
        for i,t in lab.items():
            r=pred[mode,i]
            v=saved[mode,i,'M05_RQGPR']
            fold=folds[v['fold']]
            check(fold['variant']==mode and fold['train_hash']==v['train_hash'] and
                  v['n_train']==fold['n_train']==splits[v['fold']]['n_train'] and
                  fold['n_test']==splits[v['fold']]['n_test'],'train hash or size')
            eq(r['ABC'],v['pred_mm'])
            for k in ORDERS:
                eq(r[k],r[k[1]+k[0]+k[2]])
            a=[r[k] for k in ORDERS]
            eq(r['mean_mm'],fmean(a))
            eq(r['mean_log'],exp(fmean(map(log,a))))
            check(all(isfinite(x) and x>0 for x in r.values()),'output')
            ranges.append(dict(variant=mode,obs_id=i,system=t['system'],min_mm=min(a),max_mm=max(a),
                               span_mm=max(a)-min(a),cross5=int(min(a)<5<=max(a))))
        select={}
        for m in METHODS+['H','D05_Ward']:
            block=[]
            for s in systems:
                ids=[i for i,t in lab.items() if t['system']==s]
                y=[float(lab[i]['low']) for i in ids]
                if m in METHODS:
                    p=[pred[mode,i][m] for i in ids]
                    mm=p
                    top=sorted(ids,key=lambda i:-pred[mode,i][m])
                    check(sorted(p)[-2]-sorted(p)[-3]>1e-9,(s,m,'tie at two'))
                    select[s,m]=set(top[:2])
                    for rank,i in enumerate(top[:2],1):
                        picks.append(dict(variant=mode,model=m,system=s,rank=rank,obs_id=i,
                                     formula=lab[i]['formula'],pred_mm=pred[mode,i][m],Dmax_mm=lab[i]['low']))
                else:
                    p=[float(saved[mode,i,m]['score']) for i in ids]
                    mm=[float(saved[mode,i,m]['pred_mm']) for i in ids]
                metrics=scores(y,p)
                metrics['mae']=fmean(abs(a-b) for a,b in zip(mm,y))
                metrics['bias']=fmean(a-b for a,b in zip(mm,y))
                if m in ('ABC','H','D05_Ward'):
                    old=ref[mode,'M05_RQGPR' if m=='ABC' else m,s]
                    for k in fields:eq(metrics[k],old[k])
                block.append(dict(variant=mode,model=m,system=s,source=lab[ids[0]]['source_group'],
                                  n=len(ids),**metrics,ge5=sum(v>=5 for v in mm),
                                  true_ge5=sum(a>=5 and b>=5 for a,b in zip(y,mm))))
            details.extend(block)
            for weight in ('system','source'):
                units=block if weight=='system' else [avg([r for r in block if r['source']==g]) for g in groups]
                summary.append(dict(variant=mode,model=m,weight=weight,**avg(units),
                                    ge5=sum(t['ge5'] for t in block),true_ge5=sum(t['true_ge5'] for t in block)))
            for g in groups:
                kept=[r for r in block if r['source']!=g]
                omission.append(dict(variant=mode,model=m,omitted=g,systems=len(kept),**avg(kept)))
        for s in systems+['ALL']:
            sub=systems if s=='ALL' else [s]
            pts=[r for r in ranges if r['variant']==mode and r['system'] in sub]
            a=[r['span_mm'] for r in pts]
            spread.append(dict(variant=mode,system=s,n=len(a),mean=fmean(a),median=median(a),maximum=max(a),
                               over_01=sum(x>.1 for x in a),over_05=sum(x>.5 for x in a),
                               over_1=sum(x>1 for x in a),cross5=sum(r['cross5'] for r in pts),
                               distinct_lists=sum(len({frozenset(select[g,m]) for m in ORDERS})>1 for g in sub),
                               distinct_best=sum(len({max(float(lab[i]['low']) for i in select[g,m]) for m in ORDERS})>1 for g in sub)))
        pairs=[(i,j) for i,j in combinations(lab,2) if lab[i]['system']==lab[j]['system']
               and float(lab[i]['low'])!=float(lab[j]['low'])]
        check(len(pairs)==641,'pairs')
        for a,b in [('ABC',m) for m in METHODS[1:]]+[('ACB','BCA')]:
            def sign(i,j,k):
                diff=pred[mode,i][k]-pred[mode,j][k]
                return 0 if abs(diff)<=1e-9 else 1 if diff>0 else -1
            changes=[(sign(i,j,a),sign(i,j,b)) for i,j in pairs]
            contrast.append(dict(variant=mode,base=a,model=b,pairs=len(pairs),reversed=sum(u*v<0 for u,v in changes),
                        tie_change=sum((u==0)!=(v==0) for u,v in changes),
                        changed_top2=sum(select[s,a]!=select[s,b] for s in systems),
                        max_abs_mm=max(abs(pred[mode,i][a]-pred[mode,i][b]) for i in lab)))
    lookup={(t['variant'],t['model']):t for t in summary if t['weight']=='system'}
    for r in load('comparison'):
        check(r['series']==r['systems']=='9','aggregation')
        for k in fields[:-1]:eq(r[k],lookup[r['variant'],r['model']][k])
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for k,data in [('span',spans),('ranges',ranges),('spread',spread),('summary',summary),('top2',picks),
                   ('systems',details),('omit',omission),('contrast',contrast)]:
        make_csv(out/(k+'.csv'),data,verify)
    print('OK | M05, 2400 forecasts, canonical controls, pairs, top two, seven source groups')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--root',type=Path,default=HERE.parent)
    cli.add_argument('--out',type=Path,default=HERE/'tables')
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    main(args.root.resolve(),args.out.resolve(),args.check)
