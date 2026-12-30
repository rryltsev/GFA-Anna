from probe import *
from time import perf_counter
from ase.units import fs,kB
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.md.verlet import VelocityVerlet
name=sys.argv[1]; engine=sys.argv[2]
c=calc(name,engine)
arr=read('configs/probes.extxyz',':')
res={}
def efs(a):
    a.calc=c
    s=a.get_stress()
    return a.get_potential_energy(),a.get_forces(),s
for x,i in [('Ni',0),('Cu',1)]:
    a=arr[i]
    u,f,s=efs(a)
    errs=[]
    for j in [np.flatnonzero(a.numbers==z)[0] for z in np.unique(a.numbers)]:
        k=np.argmax(np.abs(f[j]))
        h=.007
        def shift(h):
            b=a.copy();b.positions[j,k]+=h
            return efs(b)[0]
        errs.append([int(j),f[j,k],(shift(-h)-shift(h))/(2*h)])
    def dil(h):
        b=a.copy(); b.set_cell(a.cell*(1+h),scale_atoms=True);return efs(b)[0]
    stress=[sum(s[:3])/3,(dil(.001)-dil(-.001))/.006/a.get_volume()]
    checks={}
    R=np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,1.]])
    for tag,m in [('rotation',R),('reflection',np.diag([1.,1.,-1.])),('translation',np.eye(3)),('image',np.eye(3)),('permutation',np.eye(3))]:
        perm=np.arange(len(a))
        if tag=='permutation':perm=perm[::-1]
        b=a[perm];b.positions[:]=b.positions@m; b.cell[:]=b.cell.array@m
        if tag=='reflection':b.cell[2]*=-1
        if tag=='translation':b.positions+=np.array([1.2,-3.7,2.99])
        if tag=='image':b.positions[::4]+=b.cell[0]
        e,g,_=efs(b)
        checks[tag]=[abs(u-e)/len(a),np.max(abs(g-f[perm]@m))]
    res[x]=dict(fd=errs,trace_over3=stress,ef=checks)
    print(x,res[x])
for i,tag in [(0,'Ni100'),(1,'Cu100'),(3,'Cu400'),(4,'Ni1000'),(5,'Cu1000')]:
    a=arr[i]
    a.calc=c
    MaxwellBoltzmannDistribution(a,temperature_K=2300,rng=np.random.default_rng(2244))
    Stationary(a)
    dyn=VelocityVerlet(a,timestep=fs,logfile=None)
    dyn.run(3)
    fpath=Path(f'runs/{name}-{tag}-speed.bin')
    with fpath.open('wb') as ff:
        start=perf_counter()
        for k in range(20):
            dyn.run(1)
            ff.write(a.positions.astype('<f4').tobytes())
            if k%10==0:
                print(tag,k,a.get_total_energy(),a.get_temperature(),-a.get_stress(include_ideal_gas=True)[:3].mean()*160.21766)
        ff.flush()
        os.fsync(ff.fileno())
        dt=perf_counter()-start
    res[tag]=dict(rate=20/dt,bytes=fpath.stat().st_size)
    print(tag,res[tag])
    Path('results/'+name+'_tech.json').write_text(json.dumps(res,indent=1))
