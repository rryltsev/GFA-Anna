"""Ward 2018, LIT04. A disjoint upstream classifier, WEKA fits with grouped evaluation."""
from dataio import *
import argparse,struct,time
import quickmesh as mesh
import extract_refs,packing
from collections import defaultdict
from itertools import product
from zipfile import ZipFile
Q=L/'fourth';W=L/'ward2018';RT=Q/'runtime';J=RT/'jdk1.8.0_514/bin'
SEEDS=[20261228,20261229,20261230,1]
LABELS=np.array(['BMG','Ribbon','None'])
MAIN='D05_Ward';PLAIN='D05_plain';GFA='D05_GFA';FIXED='D05_fixed'
MODEL=[MAIN,PLAIN,GFA,FIXED]
GIDX=np.array([j for j in range(6,209)if j not in [200,203]])
ALL=list(read(W/'embedded/attributes.csv').attribute)
G_NAMES=[ALL[i]for i in GIDX]
def check_header():
    with ZipFile(W/'Ward2018.zip')as z:
        with z.open('Ward2018/data/gfa-classifier/template.obj')as h:t=h.read(7000)
    assert len(GIDX)==201 and b''.join(b't'+struct.pack('>H',len(k))+k.encode()for k in G_NAMES)in t
    assert list(mesh.COLUMNS)==ALL[:209]
def compile_weka():
    dest=Q/'cache/classes';dest.mkdir(exist_ok=True,parents=True)
    jars=sorted(p for p in RT.glob('*.jar')if 'sources'not in p.name)
    assert len(jars)==4 and sha(RT/'weka.jar')=='41ac002540c42e9d519f904ef13fb0f12e2b5313cdc31aa7e06de458176c88eb'
    cp=os.pathsep.join(map(str,[dest,*jars]))
    subprocess.run([J/'javac.exe','-encoding','UTF-8','-cp',cp,'-d',dest,Q/'src/Forests.java'],check=True)
    return [J/'java.exe','-Xmx2600m','-Dfile.encoding=UTF-8','-Djava.awt.headless=true','-Duser.home='+str(Q/'cache'),'-Djava.util.concurrent.ForkJoinPool.common.parallelism=8','-cp',cp,'Forests']
def matrix(path,x,y=None):
    assert np.isfinite(x).all()
    if y is not None:assert np.isfinite(y).all()
    with path.open('wb') as f:
        f.write(struct.pack('>ii',*x.shape));np.ascontiguousarray(x if y is None else np.c_[x,y],dtype='>f8').tofile(f)
def predict(fn,n):
    v=np.fromfile(fn,dtype='>f8').astype(float).reshape(n,-1)
    assert np.isfinite(v).all()
    return v
def invoke(java,work,tasks):
    orders=work/'jobs.tsv'
    orders.write_text('\n'.join('\t'.join(map(str,t))for t in tasks),encoding='utf8')
    proc=subprocess.run([*java,'fit',orders],stdout=subprocess.PIPE,encoding='utf8',check=True)
    lines=[l.split('\t')for l in proc.stdout.splitlines()if l.endswith('0.0')or l.count('\t')==4]
    assert len(lines)==len(tasks),proc.stdout
    return [dict(file=P(path).name,train=int(n),predict=int(m),stages=int(k),export_error=float(err)) for path,n,m,k,err in lines]
def poolfeatures(pool,out):
    elements=mesh.ELEMENTS
    sy=list(elements.index);tab={k:elements[k].values for k in elements}
    by=defaultdict(list)
    for r in read(W/'embedded/phases.csv').itertuples():
        names=r.elements.split('|'); by[frozenset(names)].append((names,list(map(float,r.fractions.split('|'))),r.delta_e))
    ans=[]
    for t in pool.itertuples():
        f,names,x=extract_refs.features(t.formula,sy,tab)
        assert '-'.join(sorted(names))==t.system,t.formula
        f[196]=int(len(names)>1 and any(abs(x@a)<1e-6 for a in product(*(mesh.OX[k]for k in names))))
        f+=extract_refs.solve(names,x,by)+packing.compute(t.formula)
        ans.append(f)
    x=np.array(ans)[:,GIDX];assert np.isfinite(x).all(),pool.loc[~np.isfinite(x).all(1),'formula'].tolist()[:12]
    np.savez_compressed(out/'gfa_matrix.npz',X=x,obs_id=pool.obs_id.to_numpy(dtype=str),columns=np.array(G_NAMES))
    return x
def diamfeatures(d):
    arr=pd.DataFrame(index=d.obs_id,columns=ALL[:209],dtype=float)
    for system,g in d.groupby('system'):
        arr.loc[g.obs_id]=mesh.features(system,g[XYZ].to_numpy())
    assert np.isfinite(arr.values).all()
    return arr
def fingerprint(ids,x,y):
    h=hashlib.sha256('\n'.join(ids).encode())
    for a in [x,y]:h.update(np.ascontiguousarray(a,dtype='>f8').tobytes())
    return h.hexdigest()
def readpool(path):
    return read(path,keep_default_na=False).sort_values('obs_id').reset_index(drop=True)
def disjoint(pool,allrows):
    assert pool.key.is_unique and pool.obs_id.is_unique and set(pool.gfa)==set(LABELS)
    assert not set(pool.source_group)&set(allrows.source_group)
    assert not set(pool.obs_id)&set(allrows.obs_id)
    assert not set(pool.key)&set(allrows.key)
    chem=[set(s.split('-'))for s in allrows.system.unique()]
    assert not any(a<=b for s in pool.system.unique() for b in [set(s.split('-'))]for a in chem)
def run(base,out,work):
    check_header(); java=compile_weka();work.mkdir(exist_ok=True,parents=True)
    for p in ['models','environment']: (out/p).mkdir(exist_ok=True,parents=True)
    c=js(base/'config.json');d=read(base/'labels.csv');b=read(base/'training_blocked.csv')
    assert c['seeds']==SEEDS[:3]
    allrows=pd.concat([d,b],ignore_index=True).drop_duplicates('obs_id').sort_values('obs_id')
    pool=readpool(out/'pool/pool.csv');disjoint(pool,allrows)
    print('Pool',pool.gfa.value_counts().to_dict(),flush=True)
    tmp=out/'models';times={};beg=time.perf_counter()
    X=diamfeatures(allrows);write(out/'features.csv',X.reset_index())
    if c['snapshot']=='R9':
        orig=read(W/'audit/R9_features_209.csv').set_index('obs_id')
        np.testing.assert_allclose(X.loc[orig.index],orig[ALL[:209]],rtol=1e-11,atol=1e-10)
    gx=poolfeatures(pool,out);gy=pool.gfa.map(dict(zip(LABELS,range(3)))).to_numpy()
    h=fingerprint(pool.obs_id,gx,gy);times['features']=time.perf_counter()-beg
    print('Features',gx.shape,round(times['features'],2),flush=True)
    test=X.values[:,GIDX]
    matrix(work/'gtrain',gx,gy);matrix(work/'geval',test)
    jobs=[('G',seed,work/'gtrain',work/'geval',tmp/f'g{seed}.bin',work/f'g{seed}.out')for seed in SEEDS]
    begin=time.perf_counter()
    logs=invoke(java,work,jobs);times['classifier']=time.perf_counter()-begin
    probs={};extra={};raw=[]
    for t in SEEDS:
        v=predict(work/f'g{t}.out',len(X));np.testing.assert_allclose(v.sum(1),1,atol=1.e-14)
        assert v.shape[1]==3 and v.min()>=0
        probs[t]=pd.DataFrame(v,index=X.index,columns=['p_BMG','p_Ribbon','p_None'])
        extra[t]=pd.DataFrame(np.c_[v.argmax(1),v],index=X.index,columns=ALL[209:])
        raw.append(probs[t].reset_index().assign(seed=t,gfa=LABELS[v.argmax(1)],train_hash=h))
    write(out/'gfa_seeds.csv',pd.concat(raw))
    pv=np.stack([probs[t].loc[d.obs_id].values for t in SEEDS[:3]])
    avg=pv.mean(0)
    write(out/'classifier.csv',d[['obs_id','system','formula']].assign(p_BMG=avg[:,0],p_Ribbon=avg[:,1],p_None=avg[:,2],gfa=LABELS[avg.argmax(1)],sd_BMG=pv[:,:,0].std(0)))
    print('GFA',times['classifier'],flush=True)
    jobs=[];index=[];records=[];members=[];models=[];splits=list(folds(d,b,c))
    for fold,u,v in splits:
        variant='blocked'if fold=='blocked'else 'strict'
        u=u.sort_values('obs_id');assert (u.low==u.high).all()and (u.low>0).all()
        tt=read(base/'splits'/f'{fold}.csv')
        assert set(u.obs_id)==set(tt[tt.role=='train'].obs_id) and set(v.obs_id)==set(tt[tt.role=='test'].obs_id)
        for k in MODEL:
            hh=h if k==GFA else fingerprint(u.obs_id,X.loc[u.obs_id],u.low)
            n=len(pool)if k==GFA else len(u)
            index.append(dict(variant=variant,fold=fold,model_id=k,n_train=n,n_test=len(v),train_hash=hh))
            members.append(dict(variant=variant,fold=fold,model_id=k,train_hash=hh,train_ids=' '.join(u.obs_id)if k!=GFA else 'pool/pool.csv',test_ids=' '.join(v.obs_id)))
            for t in [1]if k==FIXED else SEEDS[:3]:
                if k!=GFA:
                    xx=X if k==PLAIN else pd.concat([X,extra[t]],axis=1)
                    tag=f'{fold}_{k}_{t}'
                    matrix(work/(tag+'.train'),xx.loc[u.obs_id].values,u.low.values)
                    matrix(work/(tag+'.test'),xx.loc[v.obs_id].values)
                    jobs.append(('R',t,work/(tag+'.train'),work/(tag+'.test'),tmp/(tag+'.bin'),work/(tag+'.out')))
                    models.append(dict(fold=fold,model_id=k,seed=t,features=xx.shape[1],model=tag+'.bin',inputs_hash=fingerprint(u.obs_id,xx.loc[u.obs_id],u.low)))
                records.append((fold,variant,v,k,t,n,hh))
    begin=time.perf_counter()
    logs+=invoke(java,work,jobs);times['regression']=time.perf_counter()-begin
    print('Regression',times['regression'],flush=True)
    write(out/'training.csv',index);write(out/'training_index.csv',members);write(out/'fit_models.csv',models)
    write(out/'environment/exports.csv',logs)
    frames=[]
    for fold,variant,v,k,t,n,hh in records:
        pred=probs[t].loc[v.obs_id,'p_BMG'].values if k==GFA else predict(work/f'{fold}_{k}_{t}.out',len(v))[:,0]
        frame=v[['obs_id','system','series_id','source_group','panel']].rename(columns={'series_id':'series'}).copy()
        frames.append(frame.assign(snapshot=c['snapshot'],fold=fold,variant=variant,model_id=k,seed=t,score=pred,n_train=n,train_hash=hh))
    z=pd.concat(frames,ignore_index=True);write(out/'ward_seeds.csv',z)
    assert len(z)==len(d)*20 and np.isfinite(z.score).all()
    checks=dict(classifier_rows=len(pool),class_counts=pool.gfa.value_counts().to_dict(),classifier_train_hash=h,
        feature_count=len(GIDX),seen_train_or_test_rows=0,archive_weights_used=False,regression_fits=len(jobs),classifier_fits=4)
    dump(out/'environment/fits.json',checks);dump(out/'environment/timing.json',times)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['base','out','work']:p.add_argument('--'+k,type=P,required=True)
    run(**vars(p.parse_args()))
