"""Short model-selection NpT pilot. Distinct seeds, no development/validation parents."""
from probe import *
from ase.md.bussi import Bussi
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution,Stationary
from ase.units import fs,kB
from time import perf_counter
from ase.md.verlet import VelocityVerlet
def ef(a,c):
    a.calc=c
    return a.get_potential_energy()/len(a),a.get_forces()
def run(name,tag,rep,mode):
    count,x,T,v,idx={'CuP2':([45,47,8],'Cu',1300,18.06,1),'NiRef':([60,25,15],'Ni',1300,19.35,2),
    'Ni50':([50,50,0],'Ni',1665,17.68,3),'NiP1':([55,30,15],'Ni',1300,18.9,4),
    'NiP2':([45,47,8],'Ni',1300,17.7,5),'CuP1':([55,30,15],'Cu',1300,19.2,6)}[tag]
    seed=800000+100*idx+rep*3
    rng=np.random.default_rng(seed+1)
    volrng=np.random.default_rng(seed+2)
    prefix=f'runs/{name}-{tag}-{rep}'
    if Path(prefix+'.npz').exists(): raise FileExistsError(prefix)
    a=pack(count,x,v,seed)
    c=calc(name,mode)
    MaxwellBoltzmannDistribution(a,temperature_K=2300,rng=rng)
    Stationary(a)
    if mode=='fast':
        ref=calc(name,'eager')
        u,f=ef(a,ref)
        w,g=ef(a,c)
        print('fast-eager',w-u,np.max(abs(f-g)))
        assert abs(u-w)<.001 and np.max(abs(f-g))<.01
    a.calc=c
    rows=[]; coords=[]; boxes=[]; checks=[]
    # 2 ps hot, 2 ps equilibration, 6 ps sample. Trial dlnV symmetric, external P=0.
    dt=2.
    begin=perf_counter()
    for stage,temperature,steps in [('hot',2300,1000),('equil',T,1000),('observe',T,3000)]:
        md=Bussi(a,timestep=dt*fs,temperature_K=temperature,taut=70*fs,rng=rng,logfile=None)
        start=perf_counter()
        if stage=='equil':
            a.set_momenta(a.get_momenta()*np.sqrt(T/2300))
        for i in range(0,steps,10):
            md.run(10)
            e=a.get_potential_energy(); temp=a.get_kinetic_energy()*2/(3*(len(a)-1)*kB)
            cell=a.cell.copy(); y=a.positions.copy()
            dl=volrng.uniform(-.024,.024)
            a.set_cell(cell*np.exp(dl/3),scale_atoms=True)
            e2=a.get_potential_energy()
            accept=np.log(volrng.random()) < -(e2-e)/(kB*temperature)+(len(a)+1)*dl
            if not accept:
                a.set_cell(cell);a.positions[:]=y
            else:e=e2
            assert 100<temp<6000 and np.isfinite(e)
            if i in (0,steps-10):
                u,f=ef(a,c)
                inv=a.copy();inv.positions*=-1
                w,g=ef(inv,c)
                checks.append([len(rows),w-u,np.max(abs(f+g)),np.sqrt(np.mean((f+g)**2))])
                print('inversion',checks[-1])
                if mode=='fast':
                    w,g=ef(a,ref)
                    print('fast-eager sample',w-u,np.max(abs(f-g)))
                    assert abs(w-u)<.001 and np.max(abs(f-g))<.01
            coords.append(a.positions.copy());boxes.append(a.cell[0,0])
            rows.append([len(rows)*20+20,temp,e/len(a),a.get_volume()/len(a),int(accept)])
            if (i+10)%500==0:
                print(tag,stage,i+10,'means',np.mean(rows[-50:],axis=0),'steps/s',(i+10)/(perf_counter()-start))
        print('phase',stage,perf_counter()-start)
    obs=np.array(rows)[200:]
    print('mean',obs.mean(0),'density',a.get_masses().mean()*1.6605390666/obs[:,3].mean())
    np.savez_compressed(prefix+'.npz',xyz=coords,L=boxes,z=a.numbers,masses=a.get_masses(),thermo=rows,parity=checks,
                        seed=seed,temperature=T,dt=dt,elapsed=perf_counter()-begin,origin='real_md',engine=mode)
if __name__=='__main__':
    for tag in sys.argv[4:]:run(sys.argv[1],tag,int(sys.argv[2]),sys.argv[3])
