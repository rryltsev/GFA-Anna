"""Time actual R9 inference on the local immutable LIT04 models. No retraining."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import argparse,csv,random,struct,subprocess
from pathlib import Path
from time import perf_counter as now
from tempfile import TemporaryDirectory
import numpy as np
from threadpoolctl import threadpool_limits
from gfa_bench.physics import _record_h
from dataio import L,read,heats,radii,XYZ,js,sha
import fit
from fit import mesh,packing
HERE=Path(__file__).resolve().parent
BASE=L/'runs/R9/lit04'
SEEDS=(20261228,20261229,20261230)
Q=(5,10,20,30,50)
def dump(out,name,data):
    with (out/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,data[0],lineterminator='\n')
        w.writeheader();w.writerows(data)
def compile_java(tmp,workers,main='WardOnly'):
    assert main in ('Shared','WardOnly')
    jars=sorted(p for p in fit.RT.glob('*.jar') if 'sources' not in p.name)
    assert len(jars)==4 and sha(fit.RT/'weka.jar')=='41ac002540c42e9d519f904ef13fb0f12e2b5313cdc31aa7e06de458176c88eb'
    src=BASE/'code/src/Forests.java'
    assert sha(src)==sha(fit.Q/'src/Forests.java')
    cp=os.pathsep.join(map(str,[tmp,*jars]))
    flags=['-Dfile.encoding=UTF-8','-Djava.awt.headless=true','-Duser.home='+str(tmp),'-Djava.io.tmpdir='+str(tmp)]
    subprocess.run([fit.J/'javac.exe',*['-J'+s for s in flags],'-encoding','UTF-8','-cp',cp,'-d',tmp,src,HERE/(main+'.java')],check=True)
    return [fit.J/'java.exe','-Xmx1700m','-XX:+UseSerialGC',*flags,'-cp',cp,main,str(workers)]
def start(java,s):
    models=BASE/'models'
    paths=[models/f'g{j}.bin' for j in SEEDS]+[models/f'{s}_D05_Ward_{j}.bin' for j in SEEDS]
    proc=subprocess.Popen([*java,*paths],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    assert proc.stdout.read(4)==struct.pack('>i',209)
    return proc
def predict(proc,x):
    assert x.shape[1]==209 and np.isfinite(x).all()
    n=len(x)
    proc.stdin.write(struct.pack('>i',n))
    proc.stdin.write(np.ascontiguousarray(x,dtype='>f8').tobytes())
    proc.stdin.flush()
    b=proc.stdout.read(8*n)
    assert len(b)==8*n
    return np.frombuffer(b,dtype='>f8').astype(float)
def centres(s):
    elements=s.split('-')
    m={'elements':elements,'centres':{},'details':{},'status':{}}
    r=np.array([radii[e] for e in elements])
    h=np.array([[0 if a==b else heats[tuple(sorted([a,b]))] for b in elements] for a in elements])
    _record_h(m,r,h,False)
    return np.asarray(m['centres']['H'])
def score(x,c):
    return -50*np.abs(x[:,None,:]-c[None,:,:]).sum(2).min(1)
def choose(z,k,rng):
    order=np.argsort(-z,kind='stable')
    cut=z[order[k-1]]
    high=order[z[order]>cut+1e-9]
    tied=order[np.abs(z[order]-cut)<=1e-9]
    slots=k-len(high)
    return np.concatenate([high,rng.choice(tied,slots,replace=False)])
def plan(domain):
    jobs=[('direct',100,'new'),('direct',100,'features'),('direct',100,'predictions'),
          ('H',20,'features'),('H',20,'predictions'),('H',20,'centres'),
          ('random',20,'new'),('H_only',0,'new')]
    jobs.extend(('H',q,'new') for q in Q)
    if domain=='panel':jobs.extend(('H_skip',q,'new') for q in Q)
    return jobs
def timed(proc,s,x,domain,cache,rep,job):
    which,pct,reuse=job
    n=len(x)
    k=n if which=='direct' else max(2,(pct*n+99)//100)
    begin=now()
    rng=np.random.default_rng(20261900+rep)
    ch=which.startswith('H')
    c=(cache[0] if reuse=='centres' else centres(s)) if ch else None
    t1=now()
    z=score(x,c) if ch else None
    t2=now()
    if ch:idx=choose(z,k,rng)
    elif which=='random':idx=rng.choice(n,k,replace=False)
    else:idx=slice(None)
    bypass=which=='H_only' or (which=='H_skip' and k==2)
    t3=now()
    if not bypass and reuse!='predictions':
        mat=cache[1][idx] if reuse=='features' else mesh.features(s,x[idx])
    t4=now()
    if not bypass:pred=cache[2][idx] if reuse=='predictions' else predict(proc,mat)
    t5=now()
    final=idx if bypass else (choose(pred,2,rng) if which=='direct' else idx[choose(pred,2,rng)])
    end=now()
    assert len(set(final))==2 and min(final)>=0 and max(final)<n
    h_err=float(np.max(np.abs(z-cache[3]))) if ch else 0.
    w_err=0. if bypass else float(np.max(np.abs(pred-cache[2][idx])))
    assert h_err<1e-10 and w_err<1e-10,(s,domain,job,h_err,w_err)
    return dict(system=s,domain=domain,rep=rep,method=which,pct=pct,reuse=reuse,n=n,k=k,
                ward_rows=0 if bypass or reuse=='predictions' else k,centre_s=t1-begin,H_s=t2-t1,
                select_s=t3-t2,features_s=t4-t3,infer_s=t5-t4,sort_s=end-t5,total_s=end-begin,
                err_H=h_err,err_Ward=w_err)

def run(out,workers,reps,limit):
    if not __debug__:raise ValueError('Enable assertions')
    assert reps>=3 and workers>0
    out=out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    d=read(BASE/'labels.csv')
    ref=read(BASE/'predictions.csv').query("variant=='strict'").pivot(index='obs_id',columns='model_id',values='score')
    geo=js(L/'runs/R9/lit01/centres.json')
    prep=[];records=[];build=now()
    with TemporaryDirectory(dir=out.parent) as path,threadpool_limits(limits=1):
        java=compile_java(Path(path),workers)
        compile_s=now()-build
        start_phase=now();mesh.phases();phase_s=now()-start_phase
        for system,g in list(d.groupby('system'))[:limit]:
            t=now();proc=start(java,system);jvm_s=now()-t
            try:
                keys=tuple(system.split('-'))
                for r in range(reps):
                    mesh.hull.cache_clear();mesh.tree.cache_clear();packing.clusters.cache_clear();packing.shells.cache_clear()
                    t=now();c=centres(system);a=now()
                    mesh.hull(keys);mesh.tree(keys);b=now()
                    np.testing.assert_allclose(c,geo[system]['centres']['H'],atol=1e-14,rtol=0)
                    prep.append(dict(system=system,rep=r,workers=workers,compile_s=compile_s if len(prep)==0 else '',
                              phases_s=phase_s if len(prep)==0 else '',jvm_load_s=jvm_s if r==0 else '',
                              centre_s=a-t,mesh_setup_s=b-a))
                with np.load(BASE/'maps'/f'{system}_200.npz',allow_pickle=False) as z:
                    grid=z['fractions'];wh=z['D05_Ward'];hh=z['H']
                assert len(grid)==40000
                for domain,x,w0,h0 in [('grid',grid,wh,hh),('panel',g[XYZ].values,ref.loc[g.obs_id,'D05_Ward'].values,ref.loc[g.obs_id,'H'].values)]:
                    x=np.ascontiguousarray(x)
                    mat=mesh.features(system,x)
                    y=predict(proc,mat)
                    np.testing.assert_allclose(y,w0,atol=1e-10,rtol=0)
                    np.testing.assert_allclose(score(x,c),h0,atol=1e-10,rtol=0)
                    cache=(c,mat,y,h0)
                    for rep in range(reps):
                        jobs=plan(domain)
                        random.Random(20261901+rep).shuffle(jobs)
                        for job in jobs:records.append(timed(proc,system,x,domain,cache,rep,job))
                    del mat,cache
                proc.stdin.write(struct.pack('>i',0));proc.stdin.close()
                assert proc.wait()==0
            finally:
                if proc.poll() is None:proc.kill();proc.wait()
            dump(out,'timing',records);dump(out,'preparation',prep)
            print(system,len(records),round(now()-build,2),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--reps',type=int,default=5)
    ap.add_argument('--limit',type=int,default=9)
    run(**vars(ap.parse_args()))
