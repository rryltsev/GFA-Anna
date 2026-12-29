"""Time a Ward GFA shortlist with or without reusing the shared feature and classifier pass."""
from measure import (BASE,now,choose,compile_java,mesh,read,XYZ,start,TemporaryDirectory,
                     threadpool_limits,np,Path,struct,random,dump,argparse)

def call(proc,mode,x):
    n=len(x)
    if mode==2:assert x.ndim==1 and len(set(x))==n
    else:assert x.shape[1]==209 and np.isfinite(x).all()
    proc.stdin.write(struct.pack('>ii',n,mode))
    proc.stdin.write(np.ascontiguousarray(x,dtype='>i4' if mode==2 else '>f8').tobytes())
    proc.stdin.flush()
    b=proc.stdout.read(8*n)
    assert len(b)==8*n
    return np.frombuffer(b,dtype='>f8').astype(float)
def run(out,reps,workers):
    if not __debug__:raise ValueError('Assertions required')
    out=out.resolve();out.mkdir(exist_ok=True,parents=True)
    d=read(BASE/'labels.csv')
    ref=read(BASE/'predictions.csv').query("variant=='strict'").pivot(index='obs_id',columns='model_id',values='score')
    records=[]
    with TemporaryDirectory(dir=out.parent) as path,threadpool_limits(limits=1):
        java=compile_java(Path(path),workers,'Shared')
        begin=now()
        for s,g in d.groupby('system'):
            with np.load(BASE/'maps'/f'{s}_200.npz',allow_pickle=False) as z:
                xg=z['fractions'];wg=z['D05_Ward'];gg=z['D05_GFA']
            proc=start(java,s)
            try:
                for domain,x,w0,g0 in [('grid',xg,wg,gg),('panel',g[XYZ].values,ref.loc[g.obs_id,'D05_Ward'].values,ref.loc[g.obs_id,'D05_GFA'].values)]:
                    x=np.ascontiguousarray(x);n=len(x)
                    for rep in range(-1,reps):
                        jobs=['direct','separate','shared']
                        random.Random(20261931+rep).shuffle(jobs)
                        final={}
                        for method in jobs:
                            k=n if method=='direct' else max(2,(n+4)//5)
                            t0=now()
                            rng=np.random.default_rng(20261900+rep)
                            mat=mesh.features(s,x);a=now()
                            if method=='direct':
                                ids=slice(None)
                            else:
                                ga=call(proc,1,mat)
                                ids=choose(ga,k,rng)
                            b=now()
                            if method=='direct':pred=call(proc,0,mat)
                            elif method=='shared':pred=call(proc,2,ids)
                            else:pred=call(proc,0,mesh.features(s,x[ids]))
                            pair=choose(pred,2,rng) if method=='direct' else ids[choose(pred,2,rng)]
                            c=now()
                            final[method]=sorted(pair)
                            ge=0. if method=='direct' else float(np.max(abs(ga-g0)))
                            we=float(np.max(abs(pred-w0[ids])))
                            assert max(ge,we)<1e-10,(s,ge,we)
                            if rep>=0:
                                records.append(dict(system=s,domain=domain,method=method,rep=rep,workers=workers,n=n,k=k,
                                          classifier_rows=n+(k if method=='separate' else 0),regressor_rows=k,
                                          input_s=a-t0,first_s=b-a,second_s=c-b,total_s=c-t0,err_GFA=ge,err_Ward=we))
                        assert final['shared']==final['separate']
                proc.stdin.write(struct.pack('>i',0));proc.stdin.close()
                assert proc.wait()==0
            finally:
                if proc.poll() is None:proc.kill();proc.wait()
            dump(out,'shared',records)
            print(s,len(records),round(now()-begin,1),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--reps',type=int,default=3)
    run(**vars(ap.parse_args()))
