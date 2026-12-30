"""Serial supervisor. Only one job at once may use the GPU. Absolute deadline in +05."""
import os,datetime,json,shutil,sys,subprocess,time,traceback,fcntl
from pathlib import Path
import numpy as np
from review import report
R=Path('results')
P=json.load(open('configs/pilot.json'))
systems=list(P['systems'])
end=datetime.datetime.fromisoformat(P['stop_at']).timestamp()
def stamp():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=5))).isoformat(timespec='seconds')
def save(path,obj):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    tmp.replace(path)
def update(phase,**details):
    obj=dict(date=stamp(),phase=phase,stop=P['stop_at'],**details)
    print(obj,flush=True)
    save(R/'status.json',obj)
    try: report()
    except Exception: traceback.print_exc()
def guard(extra=0):
    if Path('STOP').exists(): raise InterruptedError('STOP')
    if time.time()+extra>end-120: raise TimeoutError('budget')
    if shutil.disk_usage('.').free<1024**3*P['free_GiB_min']: raise OSError('disk reserve')
def check():
    while not (R/'nve_exit.json').exists() or len(json.load(open(R/'nve_exit.json')))<2:
        guard()
        if (R/'nve_live.json').exists() and time.time()-(R/'nve_live.json').stat().st_mtime>1500:
            raise RuntimeError('NVE heartbeat lost')
        time.sleep(20)
    if any(json.load(open(R/'nve_exit.json')).values()):raise RuntimeError('NVE exited with error')
    dt=1.
    for s in ['Ni_P1','Cu_P1']:
        result=json.load(open(R/('nve_'+s)/'summary.json'))
        for name in ('1.0','0.5'):
            if not result['timing'][name]['restart']['passed']:raise RuntimeError(s+' failed restart '+name)
        root=Path('runs/nve')/s
        with np.load(root/'dt1.0/chunk_00000.npz') as x, np.load(root/'dt0.5/chunk_00000.npz') as y:
            for key in ('numbers','ids','xyz','cell','v'):
                if not np.array_equal(x[key],y[key]):raise RuntimeError(s+' initial state differs')
        if not result['passed']:
            c=result['comparison']
            if (c['initial_match'] and c['spectra_pass'] and c['stability_pass']
                and result['branches']['0.5']['drift_pass'] and not result['branches']['1.0']['drift_pass']):
                dt=.5
            else: raise RuntimeError(s+' requires NVE review: '+str(result['reasons']))
    return dt
def choose(speeds,dt,remaining):
    # Scale one common shortened schedule for all four alloys. Durations in fs.
    capacities=[9000,8000,7000,6000,5000,4500,4000,3500,3000,2750,2500,2250,2000,1750,1500,1250,1000,850,750,600,500,400]
    for c in capacities:
        h=min(40000,8*c); hold=min(30000,4*c); eq=min(20000,3*c)
        obs=min(60000,max(3000,5*c))
        npt=h+10*c+2*hold
        nvt=2*(eq+obs)
        projected={s:(npt/m['NPT']['sps_io']+nvt/m['NVT']['sps_io'])/dt for s,m in speeds.items()}
        cost=sum(projected.values())
        # Leave room for a new CUDA compilation, diagnostics and sustained load.
        overhead=sum(max(140,m['seconds']-sum(t['seconds'] for e in ('NPT','NVT') for t in m[e]['tests'])+60) for m in speeds.values())
        if 1.12*cost+overhead < remaining:
            return dict(dt_fs=dt,hot=h,cool_per100=c,hold=hold,equil=eq,obs=obs,total_ps_per_system=(npt+nvt)/1000,
                 K_ps=100000/c,steps_total=int(len(speeds)*(npt+nvt)/dt),estimated_seconds=cost,
                 estimated_system_s=projected,time_available_s=remaining,overhead_estimate_s=overhead,
                 source='1000 atoms 2300 K, NPT + dense NVT with output',created=stamp())
    raise TimeoutError('too little time left for four paired systems')
def child(command,cutoff):
    guard()
    p=subprocess.Popen([sys.executable,'-B',*command])
    try:
        while p.poll() is None:
            if time.time()>=cutoff:raise TimeoutError(str(command))
            guard()
            time.sleep(3)
        return p.returncode
    finally:
        if p.poll() is None:
            p.terminate()
            try:p.wait(timeout=10)
            except subprocess.TimeoutExpired:p.kill();p.wait()
def main():
    update('checking_NVE')
    dt=check()
    speeds={}
    cutoff=end-P['reserve_for_qc_seconds']
    for s in systems:
        update('timing',system=s)
        probe=R/('speed_'+s+'.json')
        if not probe.exists():
            rc=child(['src/dynamics.py','speed',s,str(dt)],cutoff)
            if rc!=0:raise RuntimeError('timing '+s+' failed')
        speeds[s]=json.load(open(probe))
        for mode in ['NPT','NVT']:
            assert speeds[s][mode]['restart']['passed'] and speeds[s][mode]['tests'][0]['dt_fs']==dt
    plan=choose(speeds,dt,cutoff-time.time())
    save(R/'plan.json',plan)
    update('plan_selected',plan=plan)
    done={}
    for s in systems:
        update('screen',system=s,finished=done)
        rc=child(['src/dynamics.py','screen',s],cutoff)
        update('diagnostics',system=s,md_exit=rc,finished=done)
        qc=child(['src/review.py',s],end-150)
        done[s]=dict(md_exit=rc,qc_exit=qc)
        save(R/'outcomes.json',done)
    ok=not any(v['md_exit'] or v['qc_exit'] for v in done.values())
    update('complete' if ok else 'partial',finished=done)
    if not ok:sys.exit(3)
if __name__=='__main__':
    lock=open(R/'supervisor.lock','a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    try:main()
    except Exception as exc:
        traceback.print_exc()
        update('stopped',reason=str(exc))
        if isinstance(exc,TimeoutError):
            for system in systems:
                if (Path('runs/screen')/system).exists() and not (R/(system+'_1300')/'qc.json').exists() and time.time()<end-250:
                    child(['src/review.py',system],end-150)
            report()
        sys.exit(1)
