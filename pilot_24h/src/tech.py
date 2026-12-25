from common import *
import subprocess,sys,traceback
def branch(a,d,system,name,dt,tmax,root):
    folder=root/name
    folder.mkdir()
    steps=round(tmax/dt); n=len(a); records=[]; io=0; buf=[]
    t0=time.perf_counter()
    for i in range(steps+1):
        it=i*dt
        a.calc.stress_now=it%10==0
        if i: d.step()
        if i%100==0: guard()
        f=a.get_forces(); e=a.get_total_energy()
        fm=float(np.linalg.norm(f,axis=1).max()); T=temperature(a)
        if not np.isfinite(fm+T+e) or T>7000 or fm>100: raise ValueError((i,T,fm,e))
        if a.calc._eager is not None: raise RuntimeError('eager fallback')
        if a.calc.stress_now: p=pressure(a)
        else: p=np.nan
        if name!='heat' or it%10==0:
            r=rmin(a)
            if r<1.35: raise ValueError((i,r))
            records.append([it,e,T,fm,r,p,a.get_kinetic_energy()])
            buf.append([a.positions.copy(),a.get_velocities()*units.fs,f.copy()])
        if i%500==0 or i==steps:
            start=time.perf_counter()
            mat=np.array(buf,np.float32); k=len(buf)
            npz(folder/f'chunk_{i:05d}.npz',xyz=mat[:,0],v=mat[:,1],forces=mat[:,2],
                cell=a.cell.array,ids=np.arange(1,n+1),numbers=a.numbers,step=np.rint(np.array(records[-k:])[:,0]/dt).astype(int),
                **dict(zip(('t_fs','e_total','T','fmax','rmin','p_GPa','kin_eV'),np.array(records[-k:]).T)))
            buf.clear()
            checkpoint(folder/'last.npz',a,d,i)
            io+=time.perf_counter()-start
        if i in (0,10,50) or i%250==0 or i==steps:
            progress('nve',system,name,i,steps,dt,time.perf_counter()-t0,T=T,fmax=fm,de_meV_atom=(e-records[0][1])*1000/n)
    wall=time.perf_counter()-t0
    res=dict(wall_s=wall,save_s=io,steps=steps,rate_sps=steps/wall)
    if name!='heat':
        arr=np.asarray(records)
        res.update(restart=restart_check(folder/'last.npz',a,d,'NVE',2300),
            drift_linear_meV_atom=float(np.polyfit(arr[:,0]/tmax,arr[:,1],1)[0]/n*1e3))
    save(folder/'timing.json',res)
    return res
def run(system):
    a,root=prepare(system,'nve')
    d=make(a,'NVT',1,2300)
    branch(a,d,system,'heat',1,P['nve_thermostat_fs'],root)
    thermal_start(a)
    checkpoint(root/'common.npz',a,None,0)
    records={}
    for dt in (1.,.5):
        b=a.copy(); b.calc=a.calc
        records[str(dt)]=branch(b,make(b,'NVE',dt,2300),system,'dt'+str(dt),dt,P['nve_fs'],root)
    a.calc.close()
    from nve_qc import analyze
    branches={}
    for dt in (1.,.5):
        chunks=sorted((root/('dt'+str(dt))).glob('chunk*.npz'))
        keys='t_fs e_total T fmax rmin v'.split()
        parts=[]
        for file in chunks:
            with np.load(file) as x: parts.append({k:x[k] for k in keys})
        branches[dt]={k:np.concatenate([v[k] for v in parts]) for k in keys}
    dest=Path('results')/('nve_'+system)
    dest.mkdir(exist_ok=True)
    summary=analyze(branches,a.numbers,dest)
    summary['timing']=records
    save(dest/'summary.json',summary)
    print(now(),system,summary,flush=True)
if __name__=='__main__':
    if len(sys.argv)>1: run(sys.argv[1])
    else:
        status={}
        for system in ('Ni_P1','Cu_P1'):
            guard()
            ret=subprocess.run([sys.executable,'-B',__file__,system])
            status[system]=ret.returncode
            save('results/nve_exit.json',status)
        print('NVE complete',status,flush=True)
        sys.exit(int(any(status.values())))
