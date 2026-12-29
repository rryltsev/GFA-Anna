"""Local strict WEKA refits grouped by identical training sets. Requires the LIT04 environment."""
from collections import defaultdict
from tempfile import TemporaryDirectory
from time import perf_counter
from pathlib import Path
import argparse,sys,csv,io

HERE=Path(__file__).resolve().parent
OLD=(20261228,20261229,20261230)
NEW=tuple(range(20261301,20261331))

def train(root,out,check):
    if not __debug__:raise RuntimeError('Enable assertions')
    root=root.resolve()
    sys.path[:0]=[str(root/'matched'),str(root/'stress')]
    from panels import folds,read as raw
    from ward import java,fit,L,read,np,pd,js
    start=perf_counter()
    base=L/'runs/R9/lit04'
    lab=read(base/'labels.csv')
    blocked=read(base/'training_blocked.csv')
    d=pd.concat([lab,blocked],ignore_index=True).set_index('obs_id',drop=False)
    assert d.index.is_unique and len(d)==161 and set(lab.obs_id)==set(read(root/'results/labels.csv').obs_id)
    fit.disjoint(fit.readpool(base/'pool/pool.csv'),d.reset_index(drop=True))
    X=read(base/'features.csv').set_index('obs_id')
    assert X.columns.tolist()==fit.ALL[:209] and X.index.tolist()==sorted(d.index)
    g=read(base/'gfa_seeds.csv',keep_default_na=False)
    assert set(g.train_hash)=={js(base/'environment/fits.json')['classifier_train_hash']}
    extra=read(root/'seeds/gfa_predictions.csv',keep_default_na=False)
    inputs={}
    for k in OLD+NEW:
        src=g if k in OLD else extra
        a=src[src.seed==k].set_index('obs_id').loc[X.index]
        p=a[['p_BMG','p_Ribbon','p_None']].values
        assert np.array_equal(a.gfa.values,fit.LABELS[p.argmax(1)])
        assert np.allclose(p.sum(axis=1),1) and p.min()>=0
        inputs[k]=pd.concat([X,pd.DataFrame(np.c_[p.argmax(1),p],index=X.index,columns=fit.ALL[209:])],axis=1)
    tests=defaultdict(set)
    mapping={}
    for c,s,tr,te in folds(root):
        key=tuple(sorted(tr))
        tests[key].update(te)
        for i in te:
            assert (c,i) not in mapping
            mapping[c,i]=key
    assert len(tests)==76 and len(mapping)==1412
    refs={(r['case'],r['obs_id'],k):float(r['Ward_'+str(k)]) for r in raw(root/'stress/inputs/refits.csv') for k in OLD}
    refs.update({('all',r['obs_id'],int(r['seed'])):float(r['score']) for r in raw(root/'seeds/ward_predictions.csv')
                 if r['variant']=='strict' and int(r['seed']) in NEW})
    assert len(refs)==7836
    controls={}
    for (c,i,k),v in refs.items():
        j=mapping[c,i],i,k
        assert controls.setdefault(j,v)==v
    out=out.resolve()
    if not check:
        if out.exists():raise FileExistsError(out)
        out.parent.mkdir(parents=True,exist_ok=True)
    predictions={}
    keys=list(tests)
    with TemporaryDirectory(dir=out.parent) as folder:
        home=Path(folder)
        jvm=java(home,base)
        for n in range(0,len(keys),3):
            with TemporaryDirectory(dir=home) as tmp:
                tasks=[];meta=[]
                for key in keys[n:n+3]:
                    tr=list(key)
                    te=sorted(tests[key])
                    a,t=d.loc[tr],d.loc[te]
                    assert (a.low==a.high).all() and (a.low>0).all()
                    for col in ('system','obs_id','series_id','source_group','key'):
                        assert not set(a[col])&set(t[col])
                    for k in OLD+NEW:
                        files=[Path(tmp)/(str(len(tasks))+ext) for ext in ('.train','.test','.bin','.out')]
                        fit.matrix(files[0],inputs[k].loc[tr].values,a.low.values)
                        fit.matrix(files[1],inputs[k].loc[te].values)
                        tasks.append(('R',k,*files))
                        meta.append((key,te,k))
                infos=fit.invoke(jvm,Path(tmp),tasks)
                for task,(key,te,k),info in zip(tasks,meta,infos):
                    assert info['train']==len(key) and info['predict']==len(te) and info['export_error']==0
                    values=fit.predict(task[-1],len(te))[:,0]
                    for i,v in zip(te,values):
                        j=key,i,k
                        assert np.isfinite(v) and v>0 and j not in predictions
                        if j in controls:assert controls[j]==v,(i,k,v,controls[j])
                        predictions[j]=v
            print(min(n+3,len(keys)),len(keys),'elapsed',round(perf_counter()-start,1),flush=True)
    assert all(predictions[mapping[c,i],i,k]==v for (c,i,k),v in refs.items())
    f=io.StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['case','obs_id',*NEW])
    for (c,i),key in mapping.items():
        w.writerow([c,i,*[format(predictions[key,i,k],'.17g') for k in NEW]])
    if check:assert out.read_text(encoding='utf8')==f.getvalue()
    else:out.write_bytes(f.getvalue().encode())
    print('fits',len(keys)*33,'controlled rows',len(refs),'strict scores',len(mapping)*30)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'ward.csv')
    ap.add_argument('--check',action='store_true')
    train(**vars(ap.parse_args()))
