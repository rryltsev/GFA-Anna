"""Audit local M13 refits separately from SI3. Released table contains no external data."""
import argparse,csv,hashlib
from pathlib import Path

def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))

def hash_ids(values):
    return hashlib.sha256('\n'.join(sorted(values)).encode()).hexdigest()

def extract(base,out):
    fits=read(base/'M13_fits.csv')
    recs=[]
    seen=set()
    for f in fits:
        k=f['model_id'],f['fold'],f['seed']
        if k in seen:raise ValueError(k)
        seen.add(k)
        panel=read(base/'splits'/(f['fold']+'.csv'))
        a=[r for r in panel if r['role']=='train']
        b=[r for r in panel if r['role']=='test']
        ids=f['train_ids'].split()
        if sorted(ids)!=sorted(r['obs_id'] for r in a):raise ValueError(k)
        for field in ('obs_id','system','key','source_group'):
            if {r[field] for r in a}&{r[field] for r in b}:raise ValueError((field,k))
        if (len(a),len(b))!=(int(f['n_train']),int(f['n_test'])):raise ValueError(k)
        recs.append(dict(model_id=k[0],fold=k[1],seed=k[2],n_train=len(a),n_test=len(b),
                         ids_hash=hash_ids(ids),test_hash=hash_ids(r['obs_id'] for r in b),
                         train_hash=f['train_hash']))
    if len(seen)!=60:raise ValueError('expected 60 refits')
    with out.open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,recs[0],lineterminator='\n')
        w.writeheader()
        w.writerows(recs)
    print('OK | 60 M13 refit logs | disjoint systems, sources, compositions and IDs')

def verify(root,file):
    splits={r['fold']:r for r in read(root/'seeds/splits.csv')}
    q=read(file)
    index={(r['model_id'],r['fold'],int(r['seed'])):r for r in q}
    if len(q)!=len(index) or len(q)!=60:raise ValueError('M13 log sizes')
    refs=[r for r in read(root/'all_rounds/predictions.csv') if r['model_id'] in ('M13_CBNN','M13_MLP')]
    if len(refs)!=480:raise ValueError('prediction counts')
    for r in refs:
        s=splits[r['fold']]
        for seed in range(20261228,20261231):
            t=index[r['model_id'],r['fold'],seed]
            if not (hash_ids(s['train_ids'].split())==t['ids_hash'] and hash_ids(s['test_ids'].split())==t['test_hash']
                    and r['obs_id'] in s['test_ids'].split() and t['train_hash']==r['train_hash']
                    and r['n_train']==s['n_train']==t['n_train'] and t['n_test']==s['n_test']):
                raise ValueError(('M13 fit mismatch',r['fold'],seed))
    print('OK | 480 M13 predictions matched to 60 new fits and 10 held-out splits')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lit01',type=Path,required=True)
    p.add_argument('--out',type=Path,default=Path(__file__).with_name('refits.csv'))
    a=p.parse_args()
    extract(a.lit01,a.out)
