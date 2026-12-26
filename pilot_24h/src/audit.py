"""Audit the on-disk trajectories in a single pass. Outputs contain no coordinates."""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np

# Values used by ASE 3.29.0 (CODATA 2014).
KB=8.617330337217213e-5
FS=0.09822694788464063
STAGES=['hot','cool1600','hold1600','equil1600','observe1600','cool1300','hold1300','equil1300','observe1300']

def digest(f):
    with f.open('rb') as h: return hashlib.file_digest(h,'sha256').hexdigest()
def read(f):
    return json.loads(f.read_text(encoding='utf-8'))
def check(x,what):
    if not x: raise ValueError(what)
def writer(file,rows):
    tmp=file.with_suffix('.new')
    with tmp.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    tmp.replace(file)
def arrays(file):
    with np.load(file) as data:
        return dict(data)
def verify_system(path,config,strict):
    records=[]; inventory=[]
    system=path.name
    manifest=read(path/'manifest.json')
    check(config['weights_sha256']==manifest['weights_sha256'],'model')
    check(read(path/'protocol.json')['plan_sha256']==digest(Path('results/plan.json')),'schedule')
    start=arrays(path/'start.npz'); z=start['numbers']; ids=start['ids']; masses=start['masses']
    check(np.array_equal(ids,np.arange(1,1001)),system+' IDs')
    for num,count in zip([40,28 if system.startswith('Ni') else 29,13],config['systems'][system][:3]):
        check((z==num).sum()==count,'composition')
    ni=1000
    next_state=start
    for name in STAGES:
        folder=path/name
        if not (folder/'stats.json').exists():
            check(not strict,'missing '+str(folder))
            break
        if name=='cool1300':
            next_state=arrays(path/'NPT_1600.npz')
        if name.startswith('equil'):
            v=arrays(path/('NVT_'+name[-4:]+'.npz'))
            scale=v['cell'][0,0]/next_state['cell'][0,0]
            check(abs(v['xyz']-next_state['xyz']*scale).max()<1e-10,'affine branch')
            check(np.array_equal(v['momenta_ASE'],next_state['momenta_ASE']),'changed momentum')
            check(abs(v['cell'][0,0]**3-v_tail)<1e-6,'incorrect average volume')
            next_state=v
        st=read(folder/'stats.json')
        traj=sorted(folder.glob('chunk*.npz'))
        nt=0; maxjump=0.; maxCOM=0.; maxT=0.; maxF=0.; volume_err=0.; lastx=None
        dur=round(st['duration_ps']*1000)
        therm=np.genfromtxt(folder/'thermo.csv',names=True,delimiter=',')
        check(np.array_equal(therm['t_fs'],np.arange(0,dur+1,10)),'thermo missing')
        check(np.isfinite(np.asarray(therm.tolist(),dtype=float)).all(),'non-finite thermodynamics')
        check(np.allclose(therm['p_GPa'],(therm['Pxx']+therm['Pyy']+therm['Pzz'])/3,rtol=1e-10,atol=1e-10),'pressure trace')
        check(np.allclose(therm['T_K'],therm['K_eV']*2/(3*(ni-1)*KB),atol=1e-5,rtol=0),'T / K')
        check(st['dt_fs']==1.,'expected 1 fs')
        obs=name.startswith('observe')
        if obs: expect=np.r_[np.arange(0,min(dur,10000)+1),np.arange(10005,dur+1,5)]
        else: expect=np.arange(0,dur+1,10)
        for file in traj:
            v=arrays(file); x=v['xyz']; t=v['t_fs']; c=v['cell']; L=c[:,0,0]
            check(np.array_equal(z,v['numbers']) and np.array_equal(ids,v['ids']),'changed atomic IDs or types')
            check(x.shape==(len(t),ni,3) and np.isfinite(x).all(),'invalid frame')
            check(np.array_equal(t,expect[nt:nt+len(t)]) and np.array_equal(t,v['step']),'time grid')
            check(np.all(L>0) and np.allclose(c,L[:,None,None]*np.eye(3),rtol=1e-11,atol=1e-11),'cell')
            if st['mode']=='NVT':check(np.all(L==next_state['cell'][0,0]),'NVT cell')
            if lastx is None:
                check(np.array_equal(x[0],next_state['xyz'].astype('f4')) and np.array_equal(c[0],next_state['cell']),'boundary')
            else:
                maxjump=max(maxjump,float(np.linalg.norm(x[0]-lastx,axis=-1).max()))
            lastx=x[-1]
            select=(t%10==0); rows=therm[(t[select]/10).astype(int)]
            volume_err=max(volume_err,float(abs(rows['V_A3']-L[select]**3).max()))
            if obs and t[0]<=10000:
                vel=v['v'].astype(float)
                check(np.isfinite(vel).all() and np.isfinite(v['forces']).all(),'velocity or force')
                com=np.einsum('tij,i->tj',vel,masses/masses.sum())
                maxCOM=max(maxCOM,float(abs(com).max()))
                temp=np.einsum('tij,i,tij->t',vel[select],masses,vel[select])/FS**2/((ni-1)*3*KB)
                maxT=max(maxT,float(abs(temp-rows['T_K']).max()))
                maxF=max(maxF,float(abs(np.linalg.norm(v['forces'][select].astype(float),axis=-1).max(1)-rows['fmax_eV_A']).max()))
            nt+=len(t)
            inventory.append(dict(system=system,stage=name,chunk=file.name,frames=len(t),size_B=file.stat().st_size,sha256=digest(file)))
        check(nt==len(expect) and maxjump<1 and maxT<1.e-4 and maxF<1e-5 and volume_err<1e-6,'frame diagnostics')
        next_state=arrays(folder/f"state_{st['steps']:07d}.npz")
        check(np.array_equal(lastx,next_state['xyz'].astype('f4')) and np.array_equal(c[-1],next_state['cell']),'last frame')
        if name.startswith('hold'):
            branch=arrays(path/('NPT_'+name[-4:]+'.npz'))
            check(all(np.array_equal(branch[k],a) for k,a in next_state.items()),'branch checkpoint')
            v_tail=therm['V_A3'][len(therm)//2:].mean()
        records.append(dict(system=system,stage=name,mode=st['mode'],duration_ps=st['duration_ps'],frames=nt,chunks=len(traj),
             max_boundary_step_A=maxjump,max_abs_dV_A3=volume_err,max_dense_dT_K=maxT if obs else None,
             max_dense_dF_eV_A=maxF if obs else None,max_dense_COM_A_fs=maxCOM if obs else None,
             restart_sha256=digest(folder/f"state_{st['steps']:07d}.npz"),passed=True))
    return records,inventory
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--partial',action='store_true',help='verify completed segments only')
    a=ap.parse_args()
    cfg=read(Path('configs/pilot.json'))
    rows=[];files=[]
    for s in cfg['systems']:
        r,f=verify_system(Path('runs/screen')/s,cfg,not a.partial)
        rows+=r;files+=f
        print(s,len(r),'segments',sum(v['frames'] for v in r),'frames')
    writer(Path('results/audit.csv'),rows)
    writer(Path('results/chunks_sha256.csv'),files)
    print(len(files),'chunks,',sum(r['frames'] for r in rows),'frames including segment boundaries')
if __name__=='__main__':main()
