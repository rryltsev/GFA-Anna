"""One independent Cu-Ni-Zr pilot replica. No resume or overwrite of another run."""
import csv, socket, sys, time, traceback
from common_md import *

def main():
    if not __debug__: raise RuntimeError('Checks must be enabled')
    check()
    device=sys.argv[1]
    slot=int(sys.argv[2])
    assert 0<=slot<18
    rep,i=divmod(slot,6)
    sid=ID[i]
    cfgfile=ROOT/'protocol.json'
    c=json.loads(cfgfile.read_text())
    assert (c['T_K'],c['dt_fs'],c['p0_bar'],c['total_steps'],c['model_sha256'])==(1566,1.,1.01325,80000,HASH)
    bench=ROOT/('passed-'+device.split(':')[0]+'.json')
    status=json.loads(bench.read_text())
    assert status['passed'] and status['model_sha256']==HASH and status['plan']==sha(PLAN)
    assert status['source']==sha(ROOT/'common_md.py')
    assert status['device']==device
    out=ROOT/'results'/sid/('r'+str(rep+1))
    out.mkdir(parents=True,exist_ok=False)
    seed=c['seed_base']+slot
    a=initial(i,seed,c['melt_K'])
    ncpu=int(os.environ['SLURM_CPUS_PER_TASK'])
    target=calculator(device,ncpu)
    a.calc=target
    # Recheck the actual node, backend and initial cell against single-thread E,F,stress.
    other=efs(a,calculator('cpu',1))
    vals=efs(a,target)
    err=[float(np.max(abs(x-y))) for x,y in zip(other,vals)]
    assert all(e<=tol for e,tol in zip(err,status['tolerances']))
    v0=a.get_volume()
    np.savez(out/'initial.npz',Z=a.numbers,pos=a.positions,cell=a.cell.array,p=a.get_momenta(),masses=a.get_masses())
    meta=dict(c,state_id=sid,replica=rep+1,counts=dict(zip(SYMBOLS,COUNTS[i])),seed=seed,
              protocol_sha256=sha(cfgfile),initial_sha256=sha(out/'initial.npz'),source_sha256=sha(Path(__file__)),
              common_sha256=status['source'],plan_sha256=status['plan'],bench_sha256=sha(bench),backend=str(target.backend),
              threads=ncpu,job=os.environ['SLURM_JOB_ID'],array_id=os.getenv('SLURM_ARRAY_JOB_ID'),slot=slot,
              cpu=str(gr.cpu_module),node=socket.gethostname(),start_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
              ase_version=ase.__version__,grace_version=gr.__version__,numpy_version=np.__version__,precheck_errors=err)
    dump(out/'meta.json',meta)
    print('START',sid,rep+1,meta['node'],meta['backend'],seed,err)
    steps=[]; cells=[]; fracs=[]
    def save(name):
        tmp=out/'writing.npz'
        np.savez(tmp,step=steps,cell=cells,frac=fracs,Z=a.numbers)
        tmp.replace(out/name)
    start=time.monotonic()
    with (out/'thermo.csv').open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['step','stage','T_K','p_bar','V_A3','Epot_eV','Ekin_eV'])
        it=0
        def record(stage):
            x=thermo(a)
            if not (np.all(np.isfinite(x)) and 100<x[0]<9000 and .52*v0<x[2]<1.85*v0):
                raise RuntimeError(f'Nonphysical state at {it}: {x}')
            w.writerow([it,stage,*x])
            if it%c['trajectory_every']==0:
                f.flush()
                steps.append(it);cells.append(a.cell.array.copy())
                fracs.append(a.get_scaled_positions(wrap=False).copy())
            if it%1000==0 or it in [100,500]:
                save('live.npz')
                msd=np.mean(np.sum(((fracs[-1]-fracs[0])@cells[0])**2,axis=1))
                rec=dict(step=it,stage=stage,T_K=float(x[0]),V_A3=float(x[2]),p_bar=float(x[1]),msd_initial_A2=float(msd),
                         elapsed_s=round(time.monotonic()-start,2),job=meta['job'],state_id=sid,replica=rep+1)
                dump(out/'progress.json',rec)
                print('progress',json.dumps(rec))
        record('initial')
        def advance(stage,nsteps,dynamics):
            nonlocal it
            stride=c['sample_every']
            assert nsteps%stride==0
            for _ in range(nsteps//stride):
                dynamics.run(stride)
                it+=stride
                record(stage)
        advance('melt',c['melt_steps'],npt(a,c['melt_K']))
        m=c['cool_stages']
        for t in np.linspace(c['melt_K'],c['T_K'],m+1)[1:]:
            dyn=npt(a,float(t))
            advance('cool',c['cool_steps']//m,dyn)
        advance('equilibrate',c['hold_before_production'],dyn)
        advance('production',c['production_steps'],dyn)
        assert it==c['total_steps'] and len(steps)==1+it//c['trajectory_every']
    save('frames.npz')
    np.savez(out/'final.npz',Z=a.numbers,pos=a.positions,cell=a.cell.array,p=a.get_momenta())
    dump(out/'done.json',dict(status='completed',phase_review='pending',step=it,job=meta['job'],
         elapsed_s=time.monotonic()-start,hashes={name:sha(out/name) for name in ['frames.npz','final.npz','thermo.csv','meta.json']}))
    print('Finished numerical trajectory. Phase review required.',sid,rep+1)
if __name__=='__main__': main()
