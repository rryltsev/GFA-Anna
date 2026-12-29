"""Measure launch-to-shutdown elapsed time per system with a fresh JVM, excluding Python imports."""
from measure import (BASE,now,centres,score,choose,compile_java,mesh,packing,read,XYZ,
                     start,predict,TemporaryDirectory,threadpool_limits,np,Path,struct,random,dump,argparse)
def run(out,reps,workers):
    if not __debug__:raise ValueError('Assertions required')
    out=out.resolve();out.mkdir(exist_ok=True,parents=True)
    d=read(BASE/'labels.csv')
    ref=read(BASE/'predictions.csv').query("variant=='strict'").pivot(index='obs_id',columns='model_id',values='score')
    records=[]
    with TemporaryDirectory(dir=out.parent) as path,threadpool_limits(limits=1):
        java=compile_java(Path(path),workers)
        mesh.phases()
        t=now()
        for s,g in d.groupby('system'):
            with np.load(BASE/'maps'/f'{s}_200.npz',allow_pickle=False) as z:
                xg=z['fractions'];wg=z['D05_Ward'];hg=z['H']
            for domain,x,w0,h0 in [('grid',xg,wg,hg),('panel',g[XYZ].values,ref.loc[g.obs_id,'D05_Ward'].values,ref.loc[g.obs_id,'H'].values)]:
                x=np.ascontiguousarray(x)
                for rep in range(reps):
                    jobs=['direct','H']+(['H_skip'] if domain=='panel' else [])
                    random.Random(20261910+rep).shuffle(jobs)
                    for m in jobs:
                        mesh.hull.cache_clear();mesh.tree.cache_clear();packing.clusters.cache_clear();packing.shells.cache_clear()
                        n=len(x);k=n if m=='direct' else max(2,(n+4)//5)
                        skip=m=='H_skip' and k==2
                        begin=now();rng=np.random.default_rng(20261900+rep)
                        if m=='direct':idx=slice(None)
                        else:
                            z=score(x,centres(s))
                            idx=choose(z,k,rng)
                        first=now()
                        if not skip:
                            proc=start(java,s)
                            try:
                                ready=now()
                                pred=predict(proc,mesh.features(s,x[idx]))
                                pair=choose(pred,2,rng)
                                proc.stdin.write(struct.pack('>i',0));proc.stdin.close()
                                assert proc.wait()==0
                            finally:
                                if proc.poll() is None:proc.kill();proc.wait()
                        else:ready=first;pair=idx
                        end=now()
                        assert len(set(pair))==2
                        h_err=float(abs(z-h0).max()) if m!='direct' else 0.
                        w_err=float(abs(pred-w0[idx]).max()) if not skip else 0.
                        assert h_err<1e-10 and w_err<1e-10
                        records.append(dict(system=s,domain=domain,method=m,rep=rep,workers=workers,n=n,k=k,
                                        ward_rows=0 if skip else k,filter_s=first-begin,jvm_load_s=ready-first,
                                        remaining_s=end-ready,total_s=end-begin,err_H=h_err,err_Ward=w_err))
            dump(out,'fresh',records)
            print(s,len(records),round(now()-t,1),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--workers',type=int,default=6)
    ap.add_argument('--reps',type=int,default=3)
    run(**vars(ap.parse_args()))
