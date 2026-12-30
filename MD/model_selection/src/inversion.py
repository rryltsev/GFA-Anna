from probe import *
from deepmd.calculator import DP
from scipy.spatial.transform import Rotation
import torch
torch.backends.cuda.matmul.allow_tf32=False
torch.backends.cudnn.allow_tf32=False
if os.environ['DP_TRITON_INFER']=='0':
    c=DP(model=str(root/'base.pt'))
    mode='eager'
else:
    c=calc('dpa')
    mode='triton'
j=dict(np.load('reference/nomad/cu46zr46al8.npz'))
a=read('configs/probes.extxyz',':')
rows=[]
for tag,b in [('NiP1',a[0]),('NiP2',a[6]),('CuP1',a[3]),('CuP2',a[1])]+[(str(j['id'][i]),Atoms(numbers=j['z'],positions=j['xyz'][i],cell=j['cell'][i],pbc=True)) for i in [5,11,17,23]]:
    b.calc=c
    u,f=b.get_potential_energy(),b.get_forces()
    rot=Rotation.from_rotvec([.3,-.7,.5]).as_matrix()
    for op,m in [('rotate',rot),('invert',-np.eye(3)),('reflect',np.diag([1.,1.,-1.])),('improper',-rot)]:
        q=b.copy(); q.calc=c
        q.positions[:]=b.positions@m
        q.cell[:]=b.cell.array@m
        if np.linalg.det(m)<0:q.cell[:]*=-1.
        delta=q.get_forces()-f@m
        rows.append(dict(tag=tag,op=op,de_per_atom=(q.get_potential_energy()-u)/len(b),dFmax=np.max(abs(delta)),rms=np.mean(delta**2)**.5))
print(mode,rows[-4:])
Path(f'results/inversion_{mode}.json').write_text(json.dumps(rows,indent=2))
