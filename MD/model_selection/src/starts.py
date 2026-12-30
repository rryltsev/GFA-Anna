from probe import *
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution,Stationary
from importlib.metadata import version
import scipy,ase
from ase.md.bussi import Bussi
import inspect
branch=sys.argv[1]
print('software',sys.version, 'ASE',ase.__version__,'numpy',np.__version__,'scipy',scipy.__version__)
print(inspect.getsource(Bussi.__init__))
print('version',version('deepmd-kit') if branch=='dpa' else version('hyff'))
out={}
for count,x,v,idx in [([45,47,8],'Cu',18.06,1),([60,25,15],'Ni',19.35,2),([50,50,0],'Ni',17.68,3)]:
    seed=800000+idx*100+3
    a=pack(count,x,v,seed)
    rng=np.random.default_rng(seed+1)
    MaxwellBoltzmannDistribution(a,temperature_K=2300,rng=rng)
    Stationary(a)
    for k,u in dict(z=a.numbers,y=a.positions,p=a.get_momenta(),cell=a.cell.array).items():out[k+str(idx)]=u
np.savez('configs/starts_'+branch+'.npz',**out)
if branch=='hyff':
    d=np.load('configs/starts_dpa.npz')
    print('maxima', {k:float(abs(u-d[k]).max()) for k,u in out.items()})
