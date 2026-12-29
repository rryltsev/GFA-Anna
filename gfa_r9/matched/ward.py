"""Local WEKA replay, from GFA_Benchmark with LIT04 imports. Never edits the snapshots."""
import argparse
from tempfile import TemporaryDirectory
from time import perf_counter
from pathlib import Path
from protocol import protocol,STATES
import os,subprocess
import fit
from dataio import L,read,write,pd,np,sha,js

def java(tmp,base):
    jars=sorted(p for p in fit.RT.glob('*.jar') if 'sources' not in p.name)
    assert len(jars)==4 and sha(fit.RT/'weka.jar')=='41ac002540c42e9d519f904ef13fb0f12e2b5313cdc31aa7e06de458176c88eb'
    src=base/'code/src/Forests.java'
    assert sha(src)==sha(fit.Q/'src/Forests.java')
    cp=os.pathsep.join(map(str,[tmp,*jars]))
    flags=['-Dfile.encoding=UTF-8','-Djava.awt.headless=true','-Duser.home='+str(tmp),
           '-Djava.io.tmpdir='+str(tmp),'-Djava.util.concurrent.ForkJoinPool.common.parallelism=6']
    subprocess.run([fit.J/'javac.exe',*['-J'+s for s in flags],'-encoding','UTF-8','-cp',cp,'-d',tmp,src],check=True)
    return [fit.J/'java.exe','-Xmx2300m',*flags,'-cp',cp,'Forests']

def run(root,out,sensitivity):
    if not __debug__:raise ValueError('Checks required')
    start=perf_counter()
    base=L/'runs/R9/lit04'
    lab=read(base/'labels.csv')
    b=read(base/'training_blocked.csv')
    d=pd.concat([lab,b],ignore_index=True).set_index('obs_id',drop=False)
    assert d.index.is_unique and len(d)==161 and set(lab.obs_id)==set(read(root/'results/labels.csv').obs_id)
    cu=set(b[b.system=='Cu-P-Pt'].obs_id)
    la=set(b[b.system=='La-Mg-Ni'].obs_id)
    assert set(b[b.low>=5].obs_id)==cu and b[~b.obs_id.isin(cu)].low.max()==2.5
    assert set(b[b.source_group=='us10036087b2'].obs_id)==cu and set(b[b.source_group=='10.1016/j.intermet.2009.04.012'].obs_id)==la
    cases=list(protocol(root,cu,la))
    states=STATES
    if sensitivity:
        cases=[case for case in cases if case[2]=='blocked' and case[1]==0]
        states=tuple(range(20261301,20261331))
    X=read(base/'features.csv').set_index('obs_id')
    assert X.columns.tolist()==fit.ALL[:209] and sorted(d.index)==list(X.index)
    g=read(base/'gfa_seeds.csv',keep_default_na=False)
    assert set(g.train_hash)=={js(base/'environment/fits.json')['classifier_train_hash']}
    if sensitivity:g=read(root/'seeds/gfa_predictions.csv',keep_default_na=False)
    fit.disjoint(fit.readpool(base/'pool/pool.csv'),d.reset_index(drop=True))
    inputs={}
    for seed in states:
        a=g[g.seed==seed].set_index('obs_id').loc[X.index]
        p=a[['p_BMG','p_Ribbon','p_None']].values
        assert np.array_equal(a.gfa.values,fit.LABELS[p.argmax(1)])
        inputs[seed]=pd.concat([X,pd.DataFrame(np.c_[p.argmax(1),p],index=X.index,columns=fit.ALL[209:])],axis=1)
    refs=read(base/'ward_seeds.csv').query('model_id=="D05_Ward"').set_index(['fold','seed','obs_id'])
    if sensitivity:refs=read(root/'seeds/ward_predictions.csv').set_index(['fold','seed','obs_id'])
    hashes=read(base/'fit_models.csv').query('model_id=="D05_Ward"').set_index(['fold','seed'])
    logs=[];records=[];errors=[]
    out=out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=out.parent) as folder:
        home=Path(folder)
        jvm=java(home,base)
        for k in range(0,len(cases),24):
            with TemporaryDirectory(dir=home) as folder2:
                tmp=Path(folder2)
                tasks=[];notes=[]
                for name,rep,f,tr,te in cases[k:k+24]:
                    a,t=d.loc[tr],d.loc[te]
                    assert all(not set(a[c])&set(t[c]) for c in ['source_group','system','key','series_id','obs_id'])
                    assert (a.low==a.high).all() and (a.low>0).all()
                    y=a.low.clip(upper=2.5) if name=='clip_Cu41' else a.low
                    logs.append(dict(case=name,rep=rep,fold=f,n=len(tr),n_sources=a.source_group.nunique(),
                                     n_systems=a.system.nunique(),n_ge5=int((y>=5).sum()),train_ids=' '.join(tr)))
                    for seed in states:
                        x=inputs[seed].loc[tr]
                        if not sensitivity and name in ('strict','blocked'):
                            assert hashes.loc[(f,seed),'inputs_hash']==fit.fingerprint(a.obs_id,x,y)
                        tag=str(len(tasks))
                        files=[tmp/(tag+suffix) for suffix in ('.train','.test','.bin','.out')]
                        fit.matrix(files[0],x.values,y.values)
                        fit.matrix(files[1],inputs[seed].loc[te].values)
                        tasks.append(('R',seed,*files))
                        notes.append((name,rep,f,seed,tr,te))
                for task,meta,info in zip(tasks,notes,fit.invoke(jvm,tmp,tasks)):
                    name,rep,f,seed,tr,te=meta
                    assert info['train']==len(tr) and info['predict']==len(te) and info['export_error']==0.
                    pred=fit.predict(task[-1],len(te))[:,0]
                    for obs,val in zip(te,pred):
                        if name in ('strict','blocked'):errors.append(abs(val-refs.loc[(f,seed,obs),'score']))
                        records.append(dict(case=name,rep=rep,fold=f,seed=seed,obs_id=obs,mm=val))
            print(len(logs),len(cases),'elapsed',round(perf_counter()-start,1),flush=True)
    assert len(errors)==(3600 if sensitivity else 720) and max(errors)==0
    print('Matches',len(errors),'max error',max(errors))
    if not sensitivity:write(out/'splits.csv',logs)
    write(out/('sensitivity.csv' if sensitivity else 'ward.csv'),records)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--sensitivity',action='store_true')
    run(**vars(p.parse_args()))
