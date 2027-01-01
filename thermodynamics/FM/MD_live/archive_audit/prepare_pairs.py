"""Generate a planning table only. These are not scheduler inputs."""
from frames import *
if __name__=='__main__':
    rows=[]
    for i,name in enumerate(['673','677','Cu','Ni','Zr']):
        sid=name if name.isdigit() else 'REF-'+name+'-1566'
        ct=next(r['counts'] for r in read(OUT/'replicas_C.csv') if r['id']==sid)
        for rep in [1,2,3]:
            for temperature in (1566,1568):
                rows.append(dict(pair=f'{name}_r{rep}',state=name,counts=ct,rep=rep,T_K=temperature,
                    seed_proposed=7310001+3*i+rep,ref_group=f'paired_{temperature}',
                    steps=80000,timestep_fs=1,sample_every=10,production=30000,p0_bar=1.01325,
                    model=load(C/'protocol.json')['model_sha256'],status='not_authorized_not_submitted'))
    save('temperature_inputs',rows)
