"""Fit paired forests for the R9 H ablation. External training rows stay local."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
from collections import Counter
import csv,argparse,hashlib
import numpy as np
from joblib import Parallel,delayed
from sklearn.ensemble import RandomForestRegressor

HERE=Path(__file__).resolve().parent
BASE=(20261228,20261229,20261230)
NEW=tuple(range(20261601,20261631))
MODELS=('RF_base','RF_BP','RF_BPH','RF_BPW','RF_BPfixed','RF_BPpad','RF_BPmin')
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))

def matrices(design,rows):
    fields=[f'f{i}' for i in range(256)]+['B','negP']+[f'd{k}{i}' for k in ('H','W','fixed') for i in (1,2,3)]
    assert list(design[0])==['obs_id']+fields
    assert [r['obs_id'] for r in design]==[r['obs_id'] for r in rows]
    x=np.array([[float(r[k]) for k in fields] for r in design])
    assert np.isfinite(x).all()
    for j in (258,261,264):
        assert np.array_equal(x[:,j:j+2].min(1),x[:,j+2])
    b=x[:,:258]
    pad=np.zeros((len(x),3))
    return [x[:,:256],b,*[np.c_[b,x[:,j:j+3]] for j in (258,261,264)],np.c_[b,pad],np.c_[b,pad[:,:2],x[:,260]]]

def split(rows,root,external,only=None):
    refs={(a['variant'],a['model_id'],a['obs_id']):a for a in read(root/'all_rounds/predictions.csv') if a['model_id'] in MODELS[:5]}
    folds=[]
    for r in read(root/'seeds/splits.csv'):
        f=r['fold']
        if only is not None and f!=only:continue
        v='blocked' if f=='blocked' else 'strict'
        if v=='blocked' and not external:continue
        a,b=[set(r[k].split()) for k in ('train_ids','test_ids')]
        tr,te=[[i for i,row in enumerate(rows) if row['obs_id'] in g] for g in (a,b)]
        assert not a&b and len(a)==len(tr)==int(r['n_train']) and len(b)==len(te)==int(r['n_test'])
        for k in ('system','source_group','series_id','key'):
            assert not {rows[i][k] for i in tr}&{rows[i][k] for i in te}
        # Ward exports the membership sets. Check the ordered IDs and labels against LIT01 below.
        labels='\n'.join(f"{rows[i]['obs_id']}|{float(rows[i]['low']):.17g}" for i in tr)
        digest=hashlib.sha256(labels.encode()).hexdigest()
        for obs in b:
            for m in MODELS[:5]:
                t=refs[v,m,obs]
                assert t['train_hash']==digest and t['fold']==f and int(t['n_train'])==len(tr)
        count=Counter(rows[i]['series_id'] for i in tr)
        ns={s:len({rows[i]['series_id'] for i in tr if rows[i]['system']==s}) for s in {rows[i]['system'] for i in tr}}
        w=np.array([1/(ns[rows[i]['system']]*count[rows[i]['series_id']]) for i in tr])
        y=np.log10([float(rows[i]['low']) for i in tr])
        folds.append((v,f,tr,te,y,w/w.mean()))
    return folds,refs

def train(seed,folds,mats):
    records=[]
    for v,f,tr,te,y,w in folds:
        values=[]
        for x in mats:
            model=RandomForestRegressor(n_estimators=100,min_samples_leaf=2,max_features=.5,random_state=seed,n_jobs=1)
            model.fit(x[tr],y,sample_weight=w)
            pred=model.predict(x[te])
            if seed==BASE[0]:np.testing.assert_array_equal(pred,model.predict(x[te[::-1]])[::-1])
            values.append(pred)
        records.extend((v,seed,i,*p) for i,p in zip(te,zip(*values)))
    return records

def main(root,out,blocked,external,design,jobs,control,compare):
    if not __debug__:raise ValueError('Enable assertions')
    assert bool(blocked)==bool(external)
    rows=read(root/'results/labels.csv')+(read(blocked) if blocked else [])
    assert len({r['obs_id'] for r in rows})==len(rows)
    mats=matrices(read(design)+(read(external) if external else []),rows)
    folds,refs=split(rows,root,external)
    # A single fold at a time, since test rows may train a different fold.
    for fold in folds:
        _,name,tr,te,y,w=fold
        shadow=[dict(r) for r in rows]
        for j in te:
            shadow[j].update(low='masked',high='masked')
        [counterfactual],_=split(shadow,root,external,name)
        assert fold[:4]==counterfactual[:4]
        for a,b in zip(fold[4:],counterfactual[4:]):np.testing.assert_array_equal(a,b)
    print(len(folds),'splits invariant to masking test labels',flush=True)
    with Parallel(n_jobs=jobs,batch_size=1) as pool:
        results=pool(delayed(train)(s,folds,mats) for s in BASE)
        err=[]
        for triple in zip(*results):
            v,_,i=triple[0][:3]
            for j,m in enumerate(MODELS[:5]):
                p=10**np.mean([r[3+j] for r in triple])
                err.append(abs(p-float(refs[v,m,rows[i]['obs_id']]['pred_mm'])))
        print(len(err),'replayed, max absolute error (mm)',max(err),flush=True)
        assert max(err)<1e-12
        if control:return
        results+=pool(delayed(train)(s,folds,mats) for s in NEW)
    out.mkdir(parents=True,exist_ok=True)
    if out.resolve()==HERE.resolve():raise ValueError('Use a separate directory for a fresh run')
    for var in (('strict','blocked') if blocked else ('strict',)):
        with (out/(var+'.csv')).open('w',encoding='utf8',newline='') as h:
            writer=csv.writer(h,lineterminator='\n')
            writer.writerow(['seed','obs_id',*MODELS])
            for batch in results:
                for v,s,i,*vals in batch:
                    if v==var:writer.writerow([s,rows[i]['obs_id'],*[format(x,'.17g') for x in vals]])
        if compare:
            assert (out/(var+'.csv')).read_bytes()==(HERE/(var+'.csv')).read_bytes(),var
            print(var,'matches the released file byte for byte')
    print(len(folds)*len(MODELS)*len(results),'forests completed')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--design',type=Path,default=HERE/'design.csv')
    ap.add_argument('--blocked',type=Path)
    ap.add_argument('--external',type=Path)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--control',action='store_true')
    ap.add_argument('--compare',action='store_true')
    main(**vars(ap.parse_args()))
