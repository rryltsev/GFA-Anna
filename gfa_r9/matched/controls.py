"""Matched controls. With no external files the released R9 design supports the strict runs."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import sys,csv,argparse
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import linprog
from sklearn.ensemble import RandomForestRegressor
from joblib import Parallel,delayed
from protocol import read,STATES,protocol
HERE=Path(__file__).resolve().parent

def lad(z,y,w):
    n=len(y); mid=np.median(z); scale=max(np.ptp(z),1e-15)
    a=np.c_[np.ones(n),(z-mid)/scale]
    r=linprog(np.r_[0,0,w],A_ub=np.block([[a,-np.eye(n)],[-a,-np.eye(n)]]),b_ub=np.r_[y,-y],
              bounds=[(None,None)]+[(0,None)]*(n+1),method='highs')
    assert r.success
    b=r.x[1]/scale
    return r.x[0]-b*mid,b

def fit(case,rows,mats):
    name,rep,f,train,test=case
    ids=set(train)
    tr=[j for j,r in enumerate(rows) if r['obs_id'] in ids]
    lookup={r['obs_id']:j for j,r in enumerate(rows)}
    te=[lookup[i] for i in test]
    assert len(tr)==len(train) and len(te)==len(test)
    for k in ('key','system','source_group','series_id','obs_id'):
        assert not {rows[i][k] for i in tr}&{rows[i][k] for i in te}
    y=np.array([float(rows[i]['low']) for i in tr])
    if name=='clip_Cu41':y=np.minimum(y,2.5)
    n=Counter(rows[i]['series_id'] for i in tr)
    ns={s:len({rows[i]['series_id'] for i in tr if rows[i]['system']==s}) for s in {rows[i]['system'] for i in tr}}
    w=np.array([1/(ns[rows[i]['system']]*n[rows[i]['series_id']]) for i in tr])
    z=-mats[1][:,-1]
    a,b=lad(z[tr],y,w)
    predictions=[a+b*z[te],np.full(len(test),np.median(y))]
    for x in mats:
        pred=[]
        for state in STATES:
            model=RandomForestRegressor(n_estimators=100,min_samples_leaf=2,max_features=.5,random_state=state,n_jobs=1)
            model.fit(x[tr],np.log10(y),sample_weight=w/w.mean())
            pred.append(model.predict(x[te]))
        predictions.append(10**np.mean(pred,axis=0))
    return [(name,rep,f,obs,*[format(val,'.17g') for val in p]) for obs,p in zip(test,zip(*predictions))]

def main(root,out,blocked,external,jobs,compare):
    if not __debug__:raise ValueError('Checks required')
    sys.path.insert(0,str(root))
    from h_feature.train import matrices
    assert bool(blocked)==bool(external) and out.resolve()!=HERE.resolve()
    ext=read(blocked) if blocked else []
    rows=read(root/'results/labels.csv')+ext
    assert len({r['obs_id'] for r in rows})==len(rows)
    design=read(root/'h_feature/design.csv')+(read(external) if external else [])
    x=matrices(design,rows)
    mats=[x[0],x[2]]
    if ext:
        cu={r['obs_id'] for r in ext if r['system']=='Cu-P-Pt'}
        la={r['obs_id'] for r in ext if r['system']=='La-Mg-Ni'}
        assert cu=={r['obs_id'] for r in ext if float(r['low'])>=5}
    else:
        log={r['case']:set(r['train_ids'].split()) for r in read(HERE/'splits.csv')}
        cu=log['blocked']-log['drop_Cu35']
        la=log['blocked']-log['drop_La35']
    cases=[t for t in protocol(root,cu,la) if ext or t[2]!='blocked']
    ref={(r['variant'],r['obs_id'],r['model_id']):r['pred_mm'] for r in read(root/'all_rounds/predictions.csv')}
    fields=['case','rep','fold','obs_id','H','Median','RF_base','RF_BPH']
    with Parallel(n_jobs=jobs,batch_size=2) as pool:
        first=[case for case in cases if case[0] in ('strict','blocked')]
        control=pool(delayed(fit)(case,rows,mats) for case in first)
        err=[abs(float(row[j])-float(ref[row[0],row[3],fields[j]])) for block in control for row in block for j in range(4,8)]
        print(len(err),'reference values, max deviation',max(err),flush=True)
        assert max(err)<1e-12
        other=pool(delayed(fit)(case,rows,mats) for case in cases if case not in first)
    out.mkdir(exist_ok=True,parents=True)
    for mode in (('strict','blocked') if ext else ('strict',)):
        path=out/(mode+'.csv')
        with path.open('w',encoding='utf-8',newline='') as h:
            w=csv.writer(h,lineterminator='\n')
            w.writerow(fields)
            w.writerows(row for block in control+other for row in block if (row[2]=='blocked')==(mode=='blocked'))
        if compare:assert path.read_bytes()==(HERE/path.name).read_bytes()
    print('OK',len(cases),'subsets, forests',6*len(cases))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--blocked',type=Path)
    ap.add_argument('--external',type=Path)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--compare',action='store_true')
    main(**vars(ap.parse_args()))
