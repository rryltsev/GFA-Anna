"""Fast numerical inference from our freshly exported WEKA trees. Check against native predictions."""
from fit import *
def paths(out,system):
    m=out/'models'
    return [m/f'g{t}.bin' for t in SEEDS]+[m/f'{system}_{FIXED if t==1 else MAIN}_{t}.bin' for t in SEEDS]+[m/f'{system}_{PLAIN}_{t}.bin' for t in SEEDS[:-1]]
def transfer(p,x):
    rows=[]
    for i in range(0,len(x),16000):
        block=x[i:i+16000];n=len(block)
        assert np.isfinite(block).all()
        p.stdin.write(struct.pack('>i',n));p.stdin.write(np.ascontiguousarray(block,dtype='>f8').tobytes());p.stdin.flush()
        buf=p.stdout.read(n*19*8)
        assert len(buf)==n*19*8
        rows.append(np.frombuffer(buf,dtype='>f8').astype(float).reshape(n,19))
    return np.vstack(rows)
def fields(y):
    assert np.isfinite(y).all()
    return {MAIN:y[:,12:15].mean(1),FIXED:y[:,15],PLAIN:y[:,16:19].mean(1),GFA:y[:,[0,3,6]].mean(1)}
def run(base,prior,out):
    c=js(base/'config.json');d=read(out/'features.csv').set_index('obs_id')
    g=read(out/'gfa_seeds.csv');u=read(out/'ward_seeds.csv').query("variant=='strict'")
    java=compile_weka()
    (out/'maps').mkdir(exist_ok=True)
    r=[]
    for s,v in u.groupby('system'):
        proc=subprocess.Popen([*java,'score',*paths(out,s)],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
        try:
            ids=v.obs_id.unique(); y=transfer(proc,d.loc[ids].to_numpy())
            ref=[g[g.seed==t].set_index('obs_id').loc[ids,['p_BMG','p_Ribbon','p_None']].to_numpy()for t in SEEDS]
            for k,ts in [(MAIN,SEEDS[:3]),(FIXED,[1]),(PLAIN,SEEDS[:3])]:
                ref.append(v[v.model_id==k].pivot(index='obs_id',columns='seed',values='score').loc[ids,ts].to_numpy())
            delta=abs(y-np.hstack(ref)).max()
            assert delta<1e-10,(s,delta)
            for n in c['grids']:
                start=time.perf_counter()
                name=f'{s}_{n}.npz'
                with np.load(prior/'maps'/name)as z:
                    keys={k:z[k]for k in z.files}
                with np.load(base/'maps'/name)as z:np.testing.assert_array_equal(z['fractions'],keys['fractions'])
                x=mesh.features(s,keys['fractions'],cache=Q/'cache/mesh')
                b=time.perf_counter();sc=fields(transfer(proc,x));del x
                tick=time.perf_counter()
                keys.update(sc)
                np.savez_compressed(out/'maps'/name,**keys)
                for k in ['M13_','Z23_']:shutil.copyfile(prior/'maps'/(k+name),out/'maps'/(k+name))
                r.append(dict(system=s,cells=n*n,obs=len(ids),max_native_error=delta,feature_seconds=b-start,
                    inference_seconds=tick-b,minimum=sc[MAIN].min(),maximum=sc[MAIN].max()))
            proc.stdin.write(struct.pack('>i',0));proc.stdin.close()
            if proc.wait()!=0:raise RuntimeError(s)
        finally:
            if proc.poll()is None:proc.kill();proc.wait()
        print(s,len(r),delta,flush=True)
        write(out/'map_checks.csv',r)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for k in ['base','prior','out']:ap.add_argument('--'+k,type=P,required=True)
    run(**vars(ap.parse_args()))
