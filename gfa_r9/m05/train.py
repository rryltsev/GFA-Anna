"""Local independent RQGPR fits from the frozen LIT01 splits. No archived training data exported."""
from pathlib import Path
from itertools import permutations,combinations
from statistics import fmean
import argparse,sys,os,csv,hashlib

HERE=Path(__file__).resolve().parent
ORDERS=[''.join(t) for t in permutations('ABC')]
FEATURES='MSdc MSdn SDdc SDdn RMS Scorr DcoE MinE'.split()
FITS=ORDERS+['feature_mean','last4']
METHODS=FITS+['mean_mm','mean_log']
def check(ok,msg):
    if not ok:raise ValueError(msg)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as file:return list(csv.DictReader(file))
def digest(rows):
    s='\n'.join(f"{r['obs_id']}|{float(r['low']):.17g}" for r in rows)
    return hashlib.sha256(s.encode()).hexdigest()
def table(out,name,rows,verify):
    path=out/(name+'.csv')
    if verify:
        ref=read(path)
        check(len(rows)==len(ref) and rows[0].keys()==ref[0].keys(),name)
        for row,base in zip(rows,ref):
            for k,v in row.items():
                if isinstance(v,str):check(v==base[k],(name,k))
                else:check(abs(float(v)-float(base[k]))<1e-9,(name,k))
    else:
        with path.open('x',encoding='utf8',newline='') as file:
            writer=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            for row in rows:
                writer.writerow({k:format(v,'.17g') if isinstance(v,float) else v for k,v in row.items()})

def split_check(train,test):
    check(len(train)>1 and len(test)>0,'empty fold')
    for key in ('source_group','key','obs_id','system'):
        check(not {r[key] for r in test}&{r[key] for r in train},'overlap '+key)
    for r in train+test:
        check(r['source_group'] and len(r['system'].split('-'))==3 and r['units']=='mm' and
              float(r['low'])==float(r['high'])>0 and r['geometry']=='rod','eligibility')

def rollup(panel,answers):
    groups={}
    for r in panel:
        groups.setdefault(r['system'],{}).setdefault(r['series_id'],[]).append(r)
    lookup={(t['variant'],t['obs_id']):t for t in answers}
    result=[]
    for mode in ('strict','blocked'):
        for model in METHODS:
            systems=[]
            for series in groups.values():
                parts=[]
                for rows in series.values():
                    y=[float(r['low']) for r in rows]
                    p=[lookup[mode,r['obs_id']][model] for r in rows]
                    pairs=list(combinations(range(len(p)),2))
                    C=fmean(.5 if abs(p[i]-p[j])<=1e-9 else float((p[i]>p[j])==(y[i]>y[j]))
                            for i,j in pairs if y[i]!=y[j])
                    cut=sorted(p)[-2]
                    needed={j for j,a in enumerate(p) if a>cut+1e-9}
                    best=[max(y[i],y[j]) for i,j in pairs if needed<={i,j} and min(p[i],p[j])>=cut-1e-9]
                    parts.append([fmean(abs(a-b) for a,b in zip(p,y)),C,best.count(max(y))/len(best),fmean(best)])
                systems.append(list(map(fmean,zip(*parts))))
            result.append(dict(variant=mode,model=model,systems=len(systems),series=sum(map(len,groups.values())),
                               **dict(zip(['mae','C','hit2','best2'],map(fmean,zip(*systems))))))
    return result

def main(lit,snapshot,out,verify):
    if not verify:out.mkdir(parents=True,exist_ok=False)
    sys.path[:0]=list(map(str,[lit/'src',lit.parent/'local_lib',lit/'packages']))
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[k]='1'
    import numpy as np
    import extra
    from scipy.spatial.distance import cdist
    from scipy.linalg import cho_solve,cho_factor
    from sklearn.preprocessing import StandardScaler
    manifest={k:h for h,k in (v.split('  ',1) for v in (snapshot/'manifest.sha256').read_text('utf-8-sig').splitlines() if v)}
    def frozen(name):
        p=snapshot/name
        check(hashlib.sha256(p.read_bytes()).hexdigest()==manifest[name],name)
        return read(p)
    panel=frozen('labels.csv')
    external=frozen('training_blocked.csv')
    orig={(r['fold'],r['obs_id']):r for r in frozen('predictions.csv') if r['model_id']=='M05_RQGPR'
          and r['variant'] in ('strict','blocked')}
    check(len(orig)==2*len(panel),'baseline')
    systems=sorted({r['system'] for r in panel})
    ids=[r['obs_id'] for r in panel+external]
    check(len(set(ids))==len(ids),'IDs')
    rows={r['obs_id']:r for r in panel+external}
    def vector(t):
        e=t['system'].split('-')
        x=[float(t['x'+str(j)]) for j in (1,2,3)]
        check(e==sorted(set(e)) and min(x)>0 and abs(sum(x)-1)<1e-9,t['obs_id'])
        return dict(zip(e,x))
    raw=[vector(t) for t in rows.values()]
    X={}
    order=np.random.default_rng(20261228).permutation(len(raw))
    shuffled=[raw[j] for j in order]
    for k,perm in zip(ORDERS,permutations(range(3))):
        matrix=extra.grouped(lambda e,x:extra.zhou([e[i] for i in perm],x[:,perm]),shuffled)
        X[k]=matrix[np.argsort(order)]
        check(np.isfinite(X[k]).all(),('missing or degenerate descriptor',k))
    for k in ORDERS:
        np.testing.assert_allclose(X[k],X[k[1]+k[0]+k[2]],atol=1e-10,rtol=0)
    X['feature_mean']=np.mean([X[k] for k in ORDERS],axis=0)
    X['last4']=X['ABC'][:,4:]
    for k in ORDERS:
        np.testing.assert_allclose(X[k][:,4:],X['last4'],atol=1e-10,rtol=0)
    features=[dict(obs_id=i,order=k,**dict(zip(FEATURES,map(float,X[k][j]))))
              for j,i in enumerate(ids[:len(panel)]) for k in ORDERS]
    if 'M05_order.csv' in manifest and snapshot==(lit/'runs/R9/lit01').resolve():
        old=frozen('M05_order.csv')
        for r in old:
            index=[j for j,t in enumerate(panel) if t['system']==r['system']]
            check(len(index)==int(r['n']),'feature coverage')
            span=np.ptp(np.array([X[k][index] for k in ORDERS]),axis=0).max(axis=0)
            np.testing.assert_allclose(span,[float(r[k]) for k in FEATURES],atol=1e-10,rtol=0)
    answers=[];foldstats=[];worst=0.
    for fold in systems+['blocked']:
        mode='blocked' if fold=='blocked' else 'strict'
        splits=frozen('splits/'+fold+'.csv')
        train=[t['obs_id'] for t in splits if t['role']=='train']
        test=[t['obs_id'] for t in splits if t['role']=='test']
        check(len(set(train+test))==len(train)+len(test),'duplicate')
        check(test==[r['obs_id'] for r in panel if mode=='blocked' or r['system']==fold],'test')
        tr=[rows[i] for i in train]
        split_check(tr,[rows[i] for i in test])
        check(all(i in (ids[:len(panel)] if mode=='strict' else ids[len(panel):]) for i in train),'pool')
        a=[ids.index(i) for i in train]
        b=[ids.index(i) for i in test]
        order=np.random.default_rng(20261228).permutation(len(b))
        y=np.array([float(t['low']) for t in tr])
        h=digest(tr)
        p={}
        for key in FITS:
            scale=StandardScaler().fit(X[key][a])
            z=scale.transform(X[key][a])
            q=scale.transform(X[key][b][order])
            def kernel(arg):
                return 2.19**2*(1+cdist(arg,z,'sqeuclidean')/(2*.16*.89**2))**(-.16)
            bias=np.mean(np.log(y))
            alpha=cho_solve(cho_factor(kernel(z)+.01*np.eye(len(z))),np.log(y)-bias)
            p[key]=np.exp(bias+kernel(q)@alpha)[np.argsort(order)]
            check(np.isfinite(p[key]).all() and (p[key]>0).all(),key)
        p['mean_mm']=np.mean([p[k] for k in ORDERS],axis=0)
        p['mean_log']=np.exp(np.mean(np.log([p[k] for k in ORDERS]),axis=0))
        foldstats.append(dict(variant=mode,fold=fold,n_train=len(a),n_test=len(b),train_hash=h))
        for j,i in enumerate(test):
            t=orig[fold,i]
            check(t['train_hash']==h and len(a)==int(t['n_train']) and t['status']=='ok',(fold,i))
            worst=max(worst,abs(float(t['pred_mm'])-p['ABC'][j]))
            answers.append(dict(variant=mode,obs_id=i,**{k:float(p[k][j]) for k in METHODS}))
    check(worst<1e-9,('canonical model',worst))
    for name,data in [('features',features),('folds',foldstats),('forecasts',answers),
                      ('comparison',rollup(panel,answers))]:table(out,name,data,verify)
    print('OK |',len(foldstats)*len(FITS),'fits,',len(answers)*len(METHODS),'outputs, max ABC error',worst)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--lit',type=Path,required=True)
    cli.add_argument('--snapshot',type=Path)
    cli.add_argument('--out',type=Path,default=HERE/'inputs')
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    main(args.lit.resolve(),(args.snapshot or args.lit/'runs/R9/lit01').resolve(),args.out.resolve(),args.check)
