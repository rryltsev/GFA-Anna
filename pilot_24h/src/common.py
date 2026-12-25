"""Run from the root of pilot_24h. Distances in A, energy in eV, time in fs."""
import datetime, hashlib, json, os, shutil, time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize
import ase
from ase import Atoms,units
from ase.md.nose_hoover_chain import IsotropicMTKNPT,NoseHooverChainNVT
from ase.md.verlet import VelocityVerlet
from ase.md.velocitydistribution import thermalize_momenta,Stationary
from hyff.calculator import HyFFCalculator
import torch
from importlib.metadata import version
P=json.load(open('configs/pilot.json'))
end=datetime.datetime.fromisoformat(P['stop_at']).timestamp()
def now():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=5))).isoformat(timespec='seconds')
def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def guard():
    if time.time()>end-120 or Path('STOP').exists(): raise TimeoutError('stop or deadline')
    if shutil.disk_usage('.').free<1024**3*P['free_GiB_min']: raise OSError('disk reserve')
def save(path, data):
    path=Path(path)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    tmp.replace(path)
def npz(path,**data):
    path=Path(path)
    tmp=path.with_suffix('.tmp.npz')
    np.savez(tmp,**data)
    tmp.replace(path)
def progress(task,system,stage,step,total,dt,seconds,**extra):
    d=dict(date=now(),task=task,system=system,stage=stage,step=step,steps=total,dt_fs=dt,
           ps=step*dt/1000,elapsed_s=seconds,rate_sps=step/seconds if seconds else 0,**extra)
    print(d,flush=True)
    save('results/'+task+'_live.json',d)
class Combined(HyFFCalculator):
    stress_now=True
    def calculate(self,atoms=None,properties=('energy',),system_changes=None):
        if self.stress_now: properties=('energy','forces','stress')
        super().calculate(atoms,properties,system_changes)
def rmin(a):
    L=a.cell[0,0]
    return float(cKDTree(a.positions%L,boxsize=L).query(a.positions%L,k=2)[0][:,1].min())
def prepare(system,task):
    guard()
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    assert torch.cuda.is_available()
    w=Path.home()/'.cache/hyff/checkpoints'/P['model']/'weights.safetensors'
    assert sha(w)==P['weights_sha256']
    base=P['seed_base']+list(P['systems']).index(system)*100+{'nve':0,'screen':1000,'speed':2000}[task]
    seeds={name:base+i+1 for i,name in enumerate(['xyz','labels','velocity','reserved'])}
    *counts,vol=P['systems'][system]
    if task=='nve': counts=[220,120,60]
    z=np.repeat([40,28 if system.startswith('Ni') else 29,13],counts)
    np.random.default_rng(seeds['labels']).shuffle(z)
    n=len(z); L=(vol*n)**(1/3)
    radii=np.where(z==40,1.58,np.where(z==13,1.39,1.25))
    def loss(p):
        y=p.reshape(-1,3)
        i,j=cKDTree(y%L,boxsize=L).query_pairs(3.2,output_type='ndarray').T
        d=y[i]-y[j]; d-=L*np.rint(d/L)
        r=np.linalg.norm(d,axis=1)
        w=np.minimum(r-radii[i]-radii[j],0)
        g=w[:,None]*d/r[:,None]
        grad=np.zeros_like(y)
        np.add.at(grad,i,g);np.add.at(grad,j,-g)
        return w@w/2,grad.ravel()
    p=minimize(loss,np.random.default_rng(seeds['xyz']).random(n*3)*L,method='L-BFGS-B',jac=True,options=dict(maxiter=95)).x
    a=Atoms(numbers=z,positions=p.reshape(-1,3)%L,cell=L*np.eye(3),pbc=True)
    assert rmin(a)>1.7
    thermalize_momenta(a,temperature_K=P['T_hot_K'],rng=np.random.default_rng(seeds['velocity']))
    thermal_start(a)
    root=Path('runs')/task/system
    root.mkdir(parents=True,exist_ok=False)
    manifest=dict(run_id=P['run']+'_'+task+'_'+system,started=now(),origin='real_md',status='technical' if task!='screen' else 'exploratory',
        system=system,N=n,seeds=seeds,RNG='numpy.default_rng PCG64',ase=ase.__version__,hyff=version('hyff'),torch=torch.__version__,
        gpu=torch.cuda.get_device_name(),numpy=np.__version__,model=P['model'],engine='fast',precision=P['precision'],weights=str(w),
        weights_sha256=sha(w),masses_u={str(int(num)):float(m) for num,m in zip(z,a.get_masses())},
        initial_v_A3=vol,initial_rmin_A=rmin(a),pbc=[True]*3,origin_A=[0]*3,atom_id='one-based stable, row i -> i+1',
        variables='ASE float64, unwrapped A, eV, fs, GPa, K, v A/fs, F eV/A',
        source={str(f):sha(f) for f in [*Path('src').glob('*.py'),Path('configs/pilot.json')]})
    save(root/'manifest.json',manifest)
    print(now(),manifest,flush=True)
    checkpoint(root/'start.npz',a,None,0)
    a.calc=Combined(P['model'],device='cuda',engine='fast',precision=P['precision'])
    return a,root
def thermal_start(a):
    Stationary(a,preserve_temperature=False)
    a.set_momenta(a.get_momenta()*np.sqrt(P['T_hot_K']/temperature(a)))
def temperature(a):
    return float(2*a.get_kinetic_energy()/((len(a)-1)*3*units.kB))
def make(a,ensemble,dt,T):
    if ensemble=='NVE':return VelocityVerlet(a,timestep=dt*units.fs,logfile=None)
    opt=dict(atoms=a,timestep=dt*units.fs,temperature_K=T,tdamp=P['tdamp_fs']*units.fs,logfile=None)
    if ensemble=='NPT':
        d=IsotropicMTKNPT(pressure_au=0.,pdamp=P['pdamp_fs']*units.fs,**opt)
    else: d=NoseHooverChainNVT(**opt)
    # The COM momentum starts at zero. Use 3(N-1) DOF for the particle thermostat.
    d._thermostat._num_atoms_global=len(a)-1
    d._thermostat._Q[0]*=(len(a)-1)/len(a)
    return d
def checkpoint(file,a,d,step):
    state=dict(numbers=a.numbers,ids=np.arange(1,len(a)+1),masses=a.get_masses(),cell=a.cell.array,
        xyz=a.positions,momenta_ASE=a.get_momenta(),step=step)
    if d is not None:
        state['dt_fs']=d.dt/units.fs
        for obj,attrs in [(d,'_q _p _eps _p_eps _volume0 _cell0 _temperature_K _kT'),
                           (getattr(d,'_thermostat',None),'_eta _p_eta _Q _kT'),
                           (getattr(d,'_barostat',None),'_xi _p_xi _R _W _kT')]:
            for attr in attrs.split():
                if hasattr(obj,attr):
                    state[('bar' if obj is getattr(d,'_barostat',None) else 'thermo' if obj is getattr(d,'_thermostat',None) else 'dyn')+attr]=getattr(obj,attr)
    npz(file,**state)
def restore(file,calc,ensemble,T):
    with np.load(file) as x:
        a=Atoms(numbers=x['numbers'],positions=x['xyz'],momenta=x['momenta_ASE'],masses=x['masses'],pbc=True,cell=x['cell'])
        a.calc=calc
        d=make(a,ensemble,float(x['dt_fs']),T)
        for k in x.files:
            for prefix,obj in [('dyn',d),('thermo',getattr(d,'_thermostat',None)),('bar',getattr(d,'_barostat',None))]:
                if k.startswith(prefix+'_'):
                    val=x[k]
                    setattr(obj,k[len(prefix):],val.item() if val.ndim==0 else val)
    return a,d
def pressure(a):
    return -float(np.mean(a.get_stress(include_ideal_gas=True)[:3]))/units.GPa
def restart_check(file,a,d,ensemble,T):
    b,db=restore(file,a.calc,ensemble,T)
    assert np.array_equal(a.positions,b.positions) and np.array_equal(a.get_momenta(),b.get_momenta())
    a.calc.stress_now=True
    d.step(); a.calc.reset(); db.step()
    delta=dict(xyz_A=float(abs(a.positions-b.positions).max()),momentum_ase=float(abs(a.get_momenta()-b.get_momenta()).max()),
               cell_A=float(abs(a.cell.array-b.cell.array).max()))
    delta['passed']=delta['xyz_A']<1e-5 and delta['momentum_ase']<.001 and delta['cell_A']<1e-5
    print('restart',delta,flush=True)
    return delta
