from pathlib import Path
import sys, json, hashlib, os
import numpy as np
from ase import Atoms
from ase.io import write,read
from scipy.spatial import cKDTree
from scipy.optimize import minimize
root=Path.home()/'tialzr-v4-local'
base=root/'runs/gpu-cu128/base.pt2'
def sha(p):
    with open(p,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def pack(counts,x,v,seed):
    species=np.repeat([40,28 if x=='Ni' else 29,13],counts)
    rng=np.random.default_rng(seed); rng.shuffle(species)
    n=len(species); L=(v*n)**(1/3)
    rads=np.where(species==40,1.58,np.where(species==13,1.39,1.25))
    def loss(p):
        y=p.reshape(-1,3)
        i,j=cKDTree(y%L,boxsize=L).query_pairs(3.2,output_type='ndarray').T
        d=y[i]-y[j]; d-=L*np.rint(d/L)
        r=np.linalg.norm(d,axis=1)
        w=np.minimum(r-rads[i]-rads[j],0)
        g=w[:,None]*d/r[:,None]
        grad=np.zeros_like(y)
        np.add.at(grad,i,g);np.add.at(grad,j,-g)
        return w@w/2,grad.ravel()
    p=minimize(loss,rng.random(n*3)*L,method='L-BFGS-B',jac=True,options=dict(maxiter=95)).x
    return Atoms(numbers=species,positions=p.reshape(-1,3)%L,cell=L*np.eye(3),pbc=True)
def check():
    a,b=[json.loads(Path('results/'+n+'.json').read_text()) for n in ['eager','triton']]
    for key in ('structures_sha256','device','torch_build','deepmd','ase','gpu','capability'):
        assert a[key]==b[key]
    assert a['model_sha256']==sha(root/'base.pt') and b['model_sha256']==sha(base)
    old=json.loads((root/'runs/gpu-cu128/selection/pretrained-acceptance.json').read_text())
    assert old['freeze_triton_level']==2 and old['passed']
    err=[]
    for u,w in zip(a['frames'],b['frames'],strict=True):
        err.append([abs(u['energy_eV']-w['energy_eV'])/u['atoms']]+[float(abs(np.subtract(u[k],w[k])).max()) for k in ['forces_eV_A','stress_eV_A3']])
    limits=[1e-5,2e-4,1e-6]
    result=dict(source=a['model_sha256'],export=b['model_sha256'],maxima=np.max(err,0).tolist(),errors=err,limits=limits,passed=bool(np.all(np.max(err,0)<=limits)))
    print(result)
    Path('results/acceptance.json').write_text(json.dumps(result,indent=2))
    assert result['passed']
def calc(name,engine='eager'):
    import torch,ase
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    assert torch.cuda.is_available()
    print('device',torch.cuda.get_device_name(), 'torch',torch.__version__,'ase',ase.__version__,'numpy',np.__version__, name,engine,flush=True)
    if name=='dpa':
        receipt=json.loads(Path('results/acceptance.json').read_text())
        assert receipt['passed'] and sha(base)==receipt['export'] and os.environ['DP_TRITON_INFER']=='2'
        from deepmd.calculator import DP
        c=DP(model=str(base))
        print('type map',c.type_dict,flush=True)
        return c
    from hyff.calculator import HyFFCalculator
    return HyFFCalculator(name,device='cuda',engine=engine)
if __name__=='__main__':
    if sys.argv[1]=='check': check()
    else:
        a=pack([55,30,15],'Ni',18.9,70201)
        b=pack([45,47,8],'Cu',18.06,70202)
        b.cell[1,0]=.37
        c=b.copy(); c.positions[::5]+=c.cell[1]
        d=pack([220,120,60],'Cu',19.7,70203)
        e=pack([550,300,150],'Ni',19.6,70204)
        f=pack([450,470,80],'Cu',18.4,70205)
        g=pack([45,47,8],'Ni',17.9,70206)
        write('configs/probes.extxyz',[a,b,c,d,e,f,g])
        print('synthetic probes written')
