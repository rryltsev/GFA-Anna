"""Matched timing probes and short pilot with independent 1600 K and 1300 K NVT branches."""
from common import *
import sys,csv
from contextlib import nullcontext
def ramp(d,T):
    # Keep chain momenta and positions continuous. Recompute inertias at the target.
    kt=units.kB*T
    th=d._thermostat; ba=d._barostat
    th._Q*=kt/th._kT
    ba._W*=kt/ba._kT; ba._R*=kt/ba._kT
    d._temperature_K=T
    d._kT=ba._kT=th._kT=kt
def segment(a,d,system,root,stage,ensemble,dt,duration,T0,T1=None,measure=False,write=True,task='screen'):
    steps=int(round(duration/dt)); assert abs(steps*dt-duration)<1.e-8
    path=root/stage; path.mkdir()
    t0=time.perf_counter(); buf=[]; io=0; temps=[]; vol=[]; p=[]; times=[]; sizes=[]
    stop=0
    with ((path/'thermo.csv').open('w',newline='') if write else nullcontext()) as stream:
        if write:
            csvout=csv.writer(stream)
            csvout.writerow('step t_fs target_K T_K p_GPa V_A3 U_eV K_eV fmax_eV_A rmin_A Pxx Pyy Pzz Pyz Pxz Pxy'.split())
        for i in range(steps+1):
            fs=i*dt
            if i%50==0:
                guard()
                if time.time()>end-P['reserve_for_qc_seconds']: raise TimeoutError('QC reserve')
            T=T0 if T1 is None else T0+(T1-T0)*i/steps
            if T1 is not None:ramp(d,T)
            a.calc.stress_now=ensemble=='NPT' or fs%10==0
            if i: d.step()
            if a.calc._eager is not None: raise RuntimeError('unplanned eager mode')
            f=a.get_forces(); t=temperature(a); fm=float(np.linalg.norm(f,axis=1).max())
            v=float(a.get_volume()); U=float(a.get_potential_energy())
            if not np.isfinite(t+fm+U+v) or t>8000 or fm>100 or not 11<v/len(a)<30: raise ValueError((system,stage,i,t,fm,v,U))
            if fs%10==0:
                press=-a.get_stress(include_ideal_gas=True)/units.GPa
                pr=float(np.mean(press[:3])); r=rmin(a)
                if not np.isfinite(press).all() or r<1.35 or abs(pr)>80: raise ValueError((system,i,pr,r))
                temps.append(t); vol.append(v); p.append(pr)
                if write:csvout.writerow([i,fs,T,t,pr,v,U,a.get_kinetic_energy(),fm,r,*press])
            dense=measure and fs<=10000
            record=fs%(1 if dense else 5 if measure else 10)==0
            if write and record:
                buf.append((i,fs,a.positions.copy(),a.cell.array.copy(),a.get_velocities()*units.fs if dense else None,f.copy() if dense else None))
            if write and ((fs%500==0 and i) or i==steps):
                ts=time.perf_counter()
                if buf:
                    ix,tf,x,c,vv,ff=zip(*buf)
                    kw={} if vv[0] is None else dict(v=np.asarray(vv,np.float32),forces=np.asarray(ff,np.float32))
                    out=path/f'chunk_{i:07d}.npz'
                    npz(out,step=ix,t_fs=tf,xyz=np.asarray(x,np.float32),cell=c,numbers=a.numbers,ids=np.arange(1,len(a)+1),**kw)
                    sizes.append(out.stat().st_size); buf.clear()
                stream.flush()
                if fs%10000==0 or i==steps:checkpoint(path/f'state_{i:07d}.npz',a,d,i)
                elif task=='screen':checkpoint(path/'partial.npz',a,d,i)
                io+=time.perf_counter()-ts
            if i==steps or i%500==0:
                elapsed=time.perf_counter()-t0
                progress(task,system,stage,i,steps,dt,elapsed,T=t,v_A3=v/len(a),pressure_GPa=p[-1])
                if i: times.append([i,elapsed])
        if write:stream.flush();os.fsync(stream.fileno())
    wall=time.perf_counter()-t0
    res=dict(system=system,stage=stage,mode=ensemble,write=write,dt_fs=dt,duration_ps=duration/1000,steps=steps,
        mean_T_K=float(np.mean(temps)),mean_p_GPa=float(np.mean(p)),mean_v_A3=float(np.mean(vol)/len(a)),
        v_tail_A3=float(np.mean(vol[len(vol)//2:])/len(a)),T_target=T0 if T1 is None else T1,
        seconds=wall,rate=steps/wall,warm_rate=(steps-times[0][0])/(wall-times[0][1]) if len(times)>1 else steps/wall,
        buffer_io_s=io,trajectory_bytes=sum(sizes),completed=now())
    save(path/'stats.json',res)
    return res
def timing(system,dt):
    a,root=prepare(system,'speed')
    trials={}; t0=time.perf_counter()
    for ensemble in ['NPT','NVT']:
        d=make(a,ensemble,dt,2300)
        for j in range(15):
            a.calc.stress_now=ensemble=='NPT' or j%10==0
            d.step()
        probe=root/(ensemble+'.npz')
        checkpoint(probe,a,d,15)
        restart=restart_check(probe,a,d,ensemble,2300)
        assert restart['passed'],restart
        tests=[]
        for write in [False,True,True,False]:
            b,db=restore(probe,a.calc,ensemble,2300)
            stats=segment(b,db,system,root,ensemble+str(len(tests)),ensemble,dt,100,2300,
                 measure=ensemble=='NVT',write=write,task='speed')
            tests.append(stats)
        trials[ensemble]=dict(restart=restart,tests=tests,
            sps_io=float(np.mean([x['rate'] for x in tests if x['write']])),
            sps_plain=float(np.mean([x['rate'] for x in tests if not x['write']])))
    trials['seconds']=time.perf_counter()-t0
    save('results/speed_'+system+'.json',trials)
    a.calc.close()
def integrate(system,plan):
    dt=plan['dt_fs']
    a,root=prepare(system,'screen')
    save(root/'protocol.json',dict(plan=plan,plan_sha256=sha('results/plan.json'),origin='real_md'))
    d=make(a,'NPT',dt,2300)
    keep=[]
    def stage(a,d,name,mode,dur,start,finish=None,measure=False):
        res=segment(a,d,system,root,name,mode,dt,dur,start,finish,measure)
        keep.append(res); save(root/'stages.json',keep)
        return res
    stage(a,d,'hot','NPT',plan['hot'],2300)
    for T,prev,scale in [(1600,2300,7),(1300,1600,3)]:
        stage(a,d,'cool'+str(T),'NPT',scale*plan['cool_per100'],prev,T)
        st=stage(a,d,'hold'+str(T),'NPT',plan['hold'],T)
        branch=root/f'NPT_{T}.npz'
        checkpoint(branch,a,d,round(plan['hold']/dt))
        x=a.copy(); x.calc=a.calc
        x.set_cell(np.eye(3)*(st['v_tail_A3']*len(a))**(1/3),scale_atoms=True)
        dx=make(x,'NVT',dt,T)
        checkpoint(root/f'NVT_{T}.npz',x,dx,0)
        stage(x,dx,'equil'+str(T),'NVT',plan['equil'],T)
        stage(x,dx,'observe'+str(T),'NVT',plan['obs'],T,measure=True)
        # Continue cooling with the exact NPT state, never with NVT positions or velocities.
        if T==1600:
            a,d=restore(branch,x.calc,'NPT',T)
            assert np.array_equal(a.positions,np.load(branch)['xyz'])
    a.calc.close()
if __name__=='__main__':
    guard()
    mode,system=sys.argv[1:3]
    if mode=='speed': timing(system,float(sys.argv[3]))
    elif mode=='screen': integrate(system,json.load(open('results/plan.json')))
    else: raise ValueError(mode)
