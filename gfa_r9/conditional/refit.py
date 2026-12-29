"""Rebuild the conditional X21_C classifier in the fixed R9 folds. No network access."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import csv,hashlib,argparse
from pathlib import Path
from statistics import fmean
from collections import defaultdict
import numpy as np
from sklearn.preprocessing import MinMaxScaler
from xgboost import XGBClassifier
HERE=Path(__file__).resolve().parent
ORIGINAL=(20261228,20261229,20261230)
NEW=tuple(range(20261801,20261831))
PARAMS=dict(subsample=.8,colsample_bytree=.8,colsample_bylevel=.7,reg_lambda=.1,
            max_depth=12,n_estimators=97,learning_rate=.07,tree_method='exact',n_jobs=1)
FIELDS=['mean_Rm','spread_Eea','mean_Hf','entropy']

def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def digest(rows):
    lines='\n'.join(f"{r['obs_id']}|{float(r['low']):.17g}" for r in rows)
    return hashlib.sha256(lines.encode()).hexdigest()
def select(rows,valid,pool):
    return [j for j,r in enumerate(rows) if r['obs_id'] in pool and valid[j] and float(r['low'])>=1]
def save(out,name,rows,compare):
    with (out/name).open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,rows[0],lineterminator='\n')
        w.writeheader();w.writerows(rows)
    if compare:assert (out/name).read_bytes()==(HERE/name).read_bytes(),name

def run(root,out,external,blocked,compare,archive):
    if not __debug__:raise ValueError('Assertions required')
    assert bool(external)==bool(blocked) and out.resolve()!=HERE.resolve()
    rows=read(root/'results/labels.csv')+(read(blocked) if blocked else [])
    features=read(HERE/'design.csv')+(read(external) if external else [])
    assert list(features[0])==['obs_id',*FIELDS]
    assert len({r['obs_id'] for r in rows})==len(rows)
    assert [r['obs_id'] for r in rows]==[r['obs_id'] for r in features]
    x=np.array([[float(r[k]) for k in FIELDS] for r in features])
    valid=np.isfinite(x).all(axis=1)
    reference={(r['variant'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv') if r['model_id']=='X21_C'}
    if archive:
        old={(r['fold'],r['obs_id'],int(r['seed'])):float(r['raw_score']) for r in read(archive/'seeds.csv') if r['model_id']=='X21_C'}
        old_fits=[r for r in read(archive/'fits.csv') if r['model_id']=='X21_C']
    out.mkdir(exist_ok=True,parents=True)
    logs=defaultdict(list);results=defaultdict(list)
    errors=[];seed_errors=[]
    for split in read(root/'seeds/splits.csv'):
        f=split['fold']
        v='blocked' if f=='blocked' else 'strict'
        if not blocked and v=='blocked':continue
        pool,test=[set(split[k].split()) for k in ['train_ids','test_ids']]
        assert not pool&test
        tr=select(rows,valid,pool)
        te=[j for j,r in enumerate(rows) if r['obs_id'] in test]
        assert len(te)==int(split['n_test']) and valid[te].all()
        # Replacing every held-out label by a non-numeric value leaves selection unchanged.
        hidden=[dict(r,low='masked',high='masked') if r['obs_id'] in test else r for r in rows]
        assert tr==select(hidden,valid,pool)
        train=[hidden[j] for j in tr]
        for k in ['obs_id','source_group','key','system','series_id']:
            assert not {r[k] for r in train}&{rows[j][k] for j in te}
        assert all(float(r['low'])==float(r['high']) for r in train)
        y=np.array([int(float(r['low'])>=5) for r in train])
        assert set(y)=={0,1}
        h=digest(train)
        if archive:
            saved=[r for r in old_fits if r['fold']==f]
            assert saved and all(r['train_ids'].split()==[r['obs_id'] for r in train] for r in saved)
        systems={r['system'] for r in train}
        positive=sorted({r['system'] for r,z in zip(train,y) if z})
        sys_rate=fmean(fmean(z for r,z in zip(train,y) if r['system']==s) for s in sorted(systems))
        logs[v].append(dict(fold=f,n_pool=len(pool),n_train=len(tr),n_test=len(te),n_positive=int(y.sum()),
                            systems=len(systems),positive_systems=' '.join(positive),row_rate=float(y.mean()),
                            system_rate=sys_rate,train_hash=h,train_ids=' '.join(r['obs_id'] for r in train)))
        scale=MinMaxScaler((0.,1.)).fit(x[tr])
        a=scale.transform(x[tr]);b=scale.transform(x[te])
        assert np.max(a)<=1+1e-12 and np.min(a)>=-1e-12
        pred={};leaves=[]
        for state in ORIGINAL+NEW:
            model=XGBClassifier(random_state=state,**PARAMS).fit(a,y)
            pred[state]=model.predict_proba(b)[:,1]
            np.testing.assert_array_equal(pred[state],model.predict_proba(np.clip(b,0.,1.))[:,1])
            if state in ORIGINAL:
                np.testing.assert_array_equal(pred[state],model.predict_proba(b[::-1])[::-1,1])
                leaves.append(model.apply(b))
        groups=np.unique(np.column_stack(leaves),axis=0,return_inverse=True)[1].reshape(-1)
        for k,j in enumerate(te):
            i=rows[j]['obs_id'];r=reference[v,i]
            assert r['fold']==f and r['train_hash']==h and len(tr)==int(r['n_train'])
            ps=[float(pred[state][k]) for state in ORIGINAL]
            errors.append(abs(fmean(ps)-float(r['p_ge5'])))
            if archive:seed_errors.extend(abs(z-old[f,i,state]) for z,state in zip(ps,ORIGINAL))
            outside=' '.join(label for label,value in zip(FIELDS,b[k]) if value< -1e-12 or value>1+1e-12)
            results[v].append(dict(fold=f,obs_id=i,leaf_group=int(groups[k]),outside=outside,
                                   **{str(s):format(float(z[k]),'.17g') for s,z in pred.items()}))
    assert max(errors)<1e-14 and (not archive or max(seed_errors)<1e-14)
    for v in results:
        save(out,v+'.csv',results[v],compare)
        save(out,v+'_fits.csv',logs[v],compare)
    print('OK |',len(errors),'mean forecasts, max error',max(errors),len(seed_errors),'archived seed values, max error',
          max(seed_errors,default=None),sum(map(len,logs.values()))*33,'classifiers')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--blocked',type=Path)
    ap.add_argument('--external',type=Path)
    ap.add_argument('--archive',type=Path)
    ap.add_argument('--compare',action='store_true')
    run(**vars(ap.parse_args()))
