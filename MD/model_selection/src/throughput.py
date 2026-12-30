"""1000 atom timing with actual trajectory writes. Diagnostic only, not the 5 ps NVE gate."""
from probe import *
import time
from ase.units import fs
from ase.md.verlet import VelocityVerlet
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution,Stationary
m=sys.argv[1]
frames=read('configs/probes.extxyz',':')
for idx,x in ((4,'Ni'),(5,'Cu')):
    a=frames[idx]
    tag=m+'-'+x+'-fast'
    ref=np.fromfile(f'runs/{m}-{x}1000-speed.bin',dtype='<f4').reshape(-1,1000,3)
    t=time.perf_counter()
    a.calc=calc(m,'fast') if m!='dpa' else calc(m)
    MaxwellBoltzmannDistribution(a,temperature_K=2300,rng=np.random.default_rng(2244))
    Stationary(a)
    dyn=VelocityVerlet(a,timestep=fs,logfile=None)
    dyn.run(3)
    print('warmup',x,time.perf_counter()-t,flush=True)
    path=Path('runs/'+tag+'.bin')
    initial=a.get_total_energy()
    with path.open('wb') as f:
        t=time.perf_counter()
        for k in range(60):
            dyn.run(1)
            f.write(a.positions.astype('<f4').tobytes())
            if k%10==0:
                print(x,k,a.get_temperature(),a.get_total_energy(),flush=True)
        f.flush();os.fsync(f.fileno())
    dt=time.perf_counter()-t
    positions=np.fromfile(path,dtype='<f4').reshape(60,1000,3)
    delta=abs(ref-positions[:20])
    np.savez(f'runs/{tag}-checkpoint.npz',numbers=a.numbers,cell=a.cell.array,positions=a.positions,momenta=a.get_momenta())
    d=dict(np.load(f'runs/{tag}-checkpoint.npz'))
    b=Atoms(numbers=d['numbers'],cell=d['cell'],positions=d['positions'],momenta=d['momenta'],pbc=True)
    b.calc=a.calc
    dyn.run(1)
    dyn2=VelocityVerlet(b,timestep=fs,logfile=None)
    dyn2.run(1)
    result=dict(steps=60,seconds=dt,rate=60/dt,bytes=path.stat().st_size,early_max_pos_error_A=float(delta.max()),restart_pos_A=float(abs(a.positions-b.positions).max()),restart_mom_ASE=float(abs(a.get_momenta()-b.get_momenta()).max()),dE_eV_atom=(a.get_total_energy()-initial)/len(a))
    assert np.isfinite(positions).all() and result['restart_pos_A']<1e-5
    print(tag,result,flush=True)
    Path(f'results/{tag}.json').write_text(json.dumps(result,indent=2))
    if m!='dpa':a.calc.close()
