from probe import *
import time
name=sys.argv[1]
c=calc(name)
for source in sys.argv[2:]:
    ref=Path('reference')/(source+'.npz')
    out=Path('results')/(name+'-'+ref.name)
    if out.exists():raise FileExistsError(out)
    data=dict(np.load(ref))
    energy=[];forces=[];stress=[];mirror=[]
    start=time.perf_counter()
    for i,xyz in enumerate(data['xyz']):
        z=data['z'] if data['z'].ndim==1 else data['z'][i]
        a=Atoms(numbers=z,positions=xyz,cell=data['cell'][i],pbc=True)
        a.calc=c
        s=a.get_stress()
        f=a.get_forces()
        energy.append(a.get_potential_energy());stress.append(s);forces.append(f)
        if source.startswith('nomad') and len(data['xyz'])==24:
            a.positions*=-1
            mirror.append(a.get_forces())
        if (i+1)%12==0:print(source,i+1,'seconds',time.perf_counter()-start)
    assert np.isfinite(forces).all() and np.isfinite(stress).all()
    np.savez_compressed(out,forces=forces,energy=energy,stress=stress,mirror=mirror,id=data['id'],refhash=sha(ref))
    d=forces-data['forces']
    print('MODEL',name,source,'F_MAE/RMSE',abs(d).mean(),np.sqrt(np.mean(d**2)))
    if 'pressure' in data:
        dp=-np.mean(np.array(stress)[:,:3],axis=1)*160.2176634-data['pressure']
        print('dP/abs(dP)',dp.mean(),np.mean(abs(dp)))
