"""CPU only. Never import archived code or instantiate a potential."""
from pathlib import Path
import csv, json, sys, hashlib, math
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree
from ase.data import atomic_masses,chemical_symbols
from ase.units import kB,GPa
from ase.io import ulm
from harmonics import q6_vectors
OUT=Path(__file__).resolve().parent
import os
ROOT=Path(os.environ.get('GRACE_AUDIT_ROOT',OUT.parents[4])).resolve()
W=ROOT/'grace_work'
S=W/'snapshot/thermodynamics'
C=S/'chapter1/umt'
F=S/'FM/MD_live'
M=W/'miedema_pipline'
B=W/'thermo_benchmark/thermo_benchmark_suite/results_benchmark/GRACE'
CACHE=W/'processed'
EV=96.48533212331
BAR=6.02214076e-5
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
    import pandas as pd
    pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False,encoding='utf-8-sig',lineterminator='\n')
def counts(z):return dict(Counter(chemical_symbols[i] for i in z))
def legacy(e,k,p,v,n):
    return ((e/n+k/n)+(v/n)*(-p/1e4)*6.242e-3)*96.485
def block(x,b):
    m=len(x)//(2*b)*2
    i=(len(x)-m*b)//2
    a=x[i:i+m*b].reshape(m,b).mean(1)
    l,h=np.split(a,2)
    return float(max(a.std(ddof=1)/np.sqrt(m),a.reshape(-1,2).mean(1).std(ddof=1)/np.sqrt(m/2))),float((h.mean()-l.mean())/np.sqrt((l.var(ddof=1)+h.var(ddof=1))*2/m))
def stats(x,dt):
    a=x-x.mean()
    v=np.correlate(a,a,'full')[len(a)-1:]
    g=1.
    for k in range(1,len(v)-1,2):
        pair=(v[k]+v[k+1])/v[0]
        if pair<=0:break
        g+=2*pair
    return dict(g=g,tau_ps=dt*g/2,Neff=len(v)/g,delta_half=x[-(len(x)//2):].mean()-x[:len(x)//2].mean(),
        **{f'sem_{j}ps':block(x,round(j/dt))[0] for j in [1,2,3,5]})
def order(f,cell,z):
    L=np.linalg.norm(cell,axis=1)
    assert np.allclose(cell@cell.T,np.diag(L**2),atol=1.e-7)
    x=np.mod((f%1)*L,L)
    r,j=cKDTree(x,boxsize=L).query(x,k=13)
    r,j=r[:,1:],j[:,1:]
    dr=f[j]-f[:,None,:]
    u=q6_vectors(((dr-np.rint(dr))@cell)/r[...,None])
    q=np.linalg.norm(u,axis=1)
    u/=np.maximum(q[:,None],1e-12)
    links=np.einsum('ij,ikj->ik',u,u[j])>.7
    ok=links.sum(1)>=7
    root=np.arange(len(z))
    for i,k in zip(*np.where(links&ok[:,None]&ok[j])):
        root[root==root[i]]=root[j[i,k]]
    peak=np.bincount(root[ok],minlength=1).max()
    modes=[]
    for el in np.unique(z):
        a=(z==el).astype(float)
        if a.std()>0:
            modes.extend(abs((a-a.mean())@np.exp(2j*np.pi*f))**2/(len(a)*a.var()))
    return dict(q6=q.mean(),ordered=ok.mean(),cluster=int(peak),power=max(modes,default=None))
def structure(frac,cell,z):
    d=np.diff(frac,axis=0)
    d-=np.rint(d)
    dx=d@((cell[:-1]+cell[1:])/2)
    dx-=np.average(dx,axis=1,weights=atomic_masses[z])[:,None,:]
    x=np.concatenate([np.zeros_like(dx[:1]),dx.cumsum(0)])
    rows=[]
    for i in range(0,len(x),10):
        row=dict(ps=i/10,**order(frac[i],cell[i],z))
        if i:
            m=((x[i:]-x[:-i])**2).sum(2).mean(0)
            row.update(msd=m.mean(),**{'msd_'+chemical_symbols[j]:m[z==j].mean() for j in set(z)})
        rows.append(row)
    o=[r['ordered'] for r in rows]
    peak=max(r['cluster'] for r in rows)
    ms=rows[10]['msd']
    power=[r['power'] for r in rows if r['power'] is not None]
    flag=peak>=.05*len(z) or ms<2 or max(power or [0])>25 or np.abs(d).max()>.45
    return rows,dict(phase_qc='suspect' if flag else 'no_signal_in_window',peak_cluster=peak,peak_fraction=max(o),msd10=ms,msd30=rows[-1]['msd'],max_frac_step=np.abs(d).max(),power_max=max(power,default=None))
def archive(p):
    with ulm.open(str(p)) as tr:
        assert len(tr)==301 and all(tr.pbc) and 'constraints' not in tr.keys()
        z=tr.numbers;version=tr.ase_version
        mass=atomic_masses[z] if 'masses' not in tr.keys() else tr.masses
        rows=[]; pos=[]; cells=[]
        for a in tr:
            if 'numbers' in a.keys():assert np.array_equal(z,a.numbers)
            K=.5*(a.momenta**2/mass[:,None]).sum()
            V=np.linalg.det(a.cell)
            stress=np.array(a.calculator.stress)
            pc=-stress[:3].mean()/GPa*1e4
            P=pc+2*K/(3*V*GPa)*1e4
            rows.append([2*K/(3*len(z)*kB),P,V,a.calculator.energy,K,pc,*stress])
            pos.append(a.positions);cells.append(a.cell)
        cells=np.array(cells)
        return z,np.array(pos)@np.linalg.inv(cells),cells,np.array(rows).T,version
def extract(p):
    h=sha(p)
    dst=CACHE/(h+'.json')
    if dst.exists() and load(dst)['version']==3:return
    new=p.suffix=='.npz'
    if new:
        q=np.load(p)
        z=q['Z']; frac=q['frac'][-301:].astype(float);cell=q['cell'][-301:]
        assert np.array_equal(q['step'][-301:],np.arange(50000,80001,100))
        a=np.loadtxt(p.parent/'thermo.csv',delimiter=',',skiprows=1,usecols=[0,2,3,4,5,6])
        assert np.array_equal(a[:,0],np.arange(0,80001,10))
        t,pr,v,e,k=a[-3000:,1:].T
        assert np.allclose(np.linalg.det(cell),a[-3001::10,3],rtol=1e-5)
        ver=load(p.parent/'meta.json').get('ase_version')
        step=a[-3000:,0]
        aux={'source_thermo':sha(p.parent/'thermo.csv'),'seed':load(p.parent/'meta.json').get('seed'),'initial_hash':sha(p.parent/'initial.npz')}
        dt=.01
    else:
        z,frac,cell,arr,ver=archive(p)
        t,pr,v,e,k,pc=arr[:6]
        step=np.arange(0,30001,100)
        aux={};dt=.1
    n=len(z)
    p0=1.01325 if new else 1.
    u=EV*(e+k)/n
    h0=u+BAR*p0*v/n
    hi=u+BAR*pr*v/n
    old=legacy(e,k,pr,v,n)
    rho=atomic_masses[z].sum()*1.66053906660/v
    assert np.isfinite([t,pr,v,e,k]).all() and min(v)>0 and min(t)>0
    data=dict(step=step,T=t,p=pr,V=v,Epot=e,Ekin=k,H=h0,Hi=hi,O=old,rho=rho)
    if not new:data.update(p_conf=pc,stress=arr[6:])
    np.savez_compressed(dst.with_suffix('.npz'),**data)
    order_rows,phase=structure(frac,cell,z)
    summary=dict(version=3,source=p.relative_to(ROOT).as_posix(),sha=h,ase=ver,N=n,counts=counts(z),frames=len(t),
       first=int(step[0]),last=int(step[-1]),p0=p0,T=t.mean(),T_first=t[0],T_last=t[-1],T_median=np.median(t),
       dof=np.mean(2*k/t/kB),H=h0.mean(),O=old.mean(),U=u.mean(),E=EV*e.mean()/n,K=EV*k.mean()/n,
       PV=BAR*p0*v.mean()/n,p=pr.mean(),V=v.mean()/n,V_sd=v.std()/n,rho=rho.mean(),pv_inst=BAR*np.mean(pr*v)/n,
       H_inst=hi.mean(),H_prod=u.mean()+BAR*pr.mean()*v.mean()/n,H_last=h0[-1],Hi_last=hi[-1],
       O_last=old[-1],O_no0=old[1:].mean(),H_no0=h0[1:].mean(),O_100=old[9::10].mean() if new else old.mean(),
       interaction=(hi[-1]-h0[-1])-(hi-h0).mean(),maxT_dof_error=np.max(abs(t-2*k/(3*n*kB))),
       pos_start_hash=hashlib.sha256(frac[0].tobytes()).hexdigest(),
       **phase,**aux)
    if new:
        a=a[-3001::10]
        summary['O_301']=legacy(a[:,4],a[:,5],a[:,2],a[:,3],n).mean()
    windows=[];unc=[]
    for name,y in {**{x:data[x] for x in ['H','O','T','p','rho','V']},'Epot':e*EV/n,'Ekin':k*EV/n,'H_inst':hi}.items():
        unc.append(dict(quantity=name,**stats(y,dt)))
        cuts={str(i)+'ps':y[-round(i/dt):] for i in [10,15,20,25,30]}
        cuts.update(first_third=y[:len(t)//3],last_third=y[-(len(t)//3):],all=y)
        windows.append(dict(quantity=name,**{x:q.mean() for x,q in cuts.items()}))
    dst.write_text(json.dumps(dict(version=3,summary=summary,windows=windows,unc=unc,order=order_rows),default=float),encoding='utf8')
def paths():
    return sorted(B.glob('*/*/md_production.traj'))+sorted((ROOT/'umt').glob('**/completed/*/results/*/r*/frames.npz'))+sorted((M/'stucture/md_triple').glob('*/*.traj'))+sorted((W/'extension').glob('results/*/r*/frames.npz'))
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    CACHE.mkdir(exist_ok=True)
    files=paths()
    print(len(files),flush=True)
    with ProcessPoolExecutor(3) as pool:
        for i,_ in enumerate(pool.map(extract,files)):
            if i%25==0:print(i,files[i].name,flush=True)
