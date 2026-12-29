"""Replicate M12 random elemental features. strict uses released files only. blocked requires the original training CSV."""
from pathlib import Path
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import csv,hashlib,argparse,time
from collections import Counter
import numpy as np
from sklearn.ensemble import RandomForestRegressor
from joblib import Parallel,delayed

ELEMENTS='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split()
BASE=20261228
NEW=tuple(range(20261401,20261501))
TREES=(20261228,20261229,20261230)
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))

def features(data,table,k):
    result=np.empty((len(data),k*6))
    for s in sorted({r['system'] for r in data}):
        idx=[i for i,r in enumerate(data) if r['system']==s]
        x=np.array([[float(data[i][f'x{j}']) for j in (1,2,3)] for i in idx])
        p=table[[ELEMENTS.index(el) for el in s.split('-')],:k]
        assert np.allclose(x.sum(1),1,rtol=0,atol=1e-12)
        avg=x@p
        dev=(np.abs(p[None,:,:]-avg[:,None,:])*x[:,:,None]).sum(1)
        mode=np.where((np.abs(x-x.max(1,keepdims=True))<=1e-12)[:,:,None],p,np.inf).min(1)
        result[idx]=np.stack([np.broadcast_to(b,avg.shape) for b in (p.min(0),p.max(0),np.ptp(p,axis=0))]+
                             [avg,dev,mode],axis=-1).reshape(len(x),-1)
    return result

def train(seed,rows,folds):
    table=np.random.default_rng(seed).standard_normal((len(ELEMENTS),22))
    ans=[]
    for k in (5,22):
        mat=features(rows,table,k)
        for var,fold,idx,test,y,w in folds:
            vals=[]
            for state in TREES:
                model=RandomForestRegressor(n_estimators=100,min_samples_leaf=2,max_features=.5,random_state=state,n_jobs=1)
                model.fit(mat[idx],y,sample_weight=w)
                vals.append(model.predict(mat[test]))
            # Match the original round-trip through predicted millimetres.
            mm=10.**np.log10(10.**np.column_stack(vals)).mean(1)
            for i,val in zip(test,mm):
                ans.append((var,seed,k,rows[i]['obs_id'],format(val,'.17g')))
    return ans

def run(root,out,blocked,jobs,control):
    if not __debug__:raise ValueError('assertions must be enabled')
    begin=time.monotonic()
    main=read(root/'results/labels.csv')
    rows=main+(read(blocked) if blocked else [])
    assert len({r['obs_id'] for r in rows})==len(rows)
    refs=read(root/'all_rounds/predictions.csv')
    reference={(r['variant'],int(r['model_id'].removeprefix('M12_random')),r['obs_id']):r for r in refs if r['model_id'] in ('M12_random5','M12_random22')}
    folds=[]
    for r in read(root/'seeds/splits.csv'):
        f=r['fold']
        variant='blocked' if f=='blocked' else 'strict'
        if variant=='blocked' and not blocked:continue
        a=set(r['train_ids'].split())
        b=set(r['test_ids'].split())
        idx=[j for j,row in enumerate(rows) if row['obs_id'] in a]
        test=[j for j,row in enumerate(rows) if row['obs_id'] in b]
        assert not a&b and len(idx)==len(a)==int(r['n_train']) and len(test)==len(b)==int(r['n_test'])
        for col in ('system','source_group','key'):
            assert not {rows[j][col] for j in idx}&{rows[j][col] for j in test}
        train_hash=hashlib.sha256('\n'.join(f"{rows[j]['obs_id']}|{float(rows[j]['low']):.17g}" for j in idx).encode()).hexdigest()
        for i in b:
            for k in (5,22):
                ref=reference[variant,k,i]
                assert ref['train_hash']==train_hash and ref['fold']==f
        sizes=Counter(rows[j]['series_id'] for j in idx)
        nseries={s:len({rows[j]['series_id'] for j in idx if rows[j]['system']==s}) for s in {rows[j]['system'] for j in idx}}
        w=np.array([1/(sizes[rows[j]['series_id']]*nseries[rows[j]['system']]) for j in idx])
        w/=w.mean()
        target=np.log10([float(rows[j]['low']) for j in idx])
        folds.append((variant,f,idx,test,target,w))
    base_rows=train(BASE,rows,folds)
    diff=max(abs(float(v)-float(reference[var,k,i]['pred_mm'])) for var,seed,k,i,v in base_rows)
    print('Control',len(base_rows),'predictions, max error',diff,'time',round(time.monotonic()-begin,2),flush=True)
    if diff>1e-11:raise ValueError('reference mismatch')
    if control:return
    results=[base_rows]
    stream=Parallel(n_jobs=jobs,return_as='generator',batch_size=1)(delayed(train)(seed,rows,folds) for seed in NEW)
    for i,res in enumerate(stream,1):
        results.append(res)
        if i%10==0:print('New tables',i,'elapsed',round(time.monotonic()-begin,2),flush=True)
    out.mkdir(parents=True,exist_ok=True)
    for var in ('strict','blocked') if blocked else ('strict',):
        values=[r[1:] for batch in results for r in batch if r[0]==var]
        assert len(values)==101*2*120 and len({x[:3] for x in values})==len(values)
        with (out/(var+'.csv')).open('w',encoding='utf-8',newline='') as file:
            writer=csv.writer(file,lineterminator='\n')
            writer.writerow(['table_seed','properties','obs_id','pred_mm'])
            writer.writerows(values)
    print('Completed',len(folds)*len(results)*2*3,'forests')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2])
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--blocked',type=Path)
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--control',action='store_true')
    opt=ap.parse_args()
    run(**vars(opt))
