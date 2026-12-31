"""Read only complete, hash-checked production windows. No UMT or external inputs."""
import argparse, csv, hashlib, json
from pathlib import Path

import numpy as np

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
refs=['REF-'+a+'-1566' for a in ['Cu','Ni','Zr']]
alloys=['657','671','685']
E=['Cu','Ni','Zr']
M=np.array([63.546,58.6934,91.224])
N_A=6.02214076e23
EV=1.602176634e-19
TO_MOL=N_A*EV/1000
PV=N_A*1e5*1e-30/1000
P0=1.01325
BLOCKS=[150,300,500] # 1.5,3,5 ps on a 10 fs output grid
MODEL='c8da113dc07e6c4543bf92d965edb637fe8e82abcd1f10491ef89aed55e41b28'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(f):
    with f.open('r',encoding='utf-8-sig',newline='') as g:return list(csv.DictReader(g))

def save(p,rows):
    if not rows:return
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r.keys())))
        w.writeheader()
        for d in rows:
            w.writerow({k:format(v,'.9g') if isinstance(v,(float,np.floating)) else v for k,v in d.items()})

def stats(x):
    # Empirical error of full mean from equally sized blocks with no shared observations.
    blocks=[x.reshape((-1,k)).mean(axis=1) for k in BLOCKS]
    errors=[b.std(ddof=1)/np.sqrt(b.size) for b in blocks]
    head,tail=np.split(blocks[1],2)
    diff=tail.mean()-head.mean()
    sigma_diff=np.sqrt(head.var(ddof=1)/head.size+tail.var(ddof=1)/tail.size)
    return dict(mean=x.mean(),sem15=errors[0],sem30=errors[1],sem50=errors[2],
                half_delta=diff,half_z=diff/sigma_diff,
                equiv_samples=x.var(ddof=1)/errors[1]**2,
                lag1_3ps=np.corrcoef(blocks[1][:-1],blocks[1][1:])[0,1])

def thermo(path):
    rows=read(path)
    assert len(rows)==8001 and all(int(r['step'])==10*k for k,r in enumerate(rows))
    for k,r in enumerate(rows):
        assert r['stage']==('initial' if k==0 else 'melt' if k<=1000 else 'cool' if k<=2000 else 'equilibrate' if k<=5000 else 'production')
    t,p,v,u,k=np.array([[float(r[col]) for col in ['T_K','p_bar','V_A3','Epot_eV','Ekin_eV']] for r in rows[-3000:]]).T
    for a in [t,p,v,u,k]:assert np.isfinite(a).all()
    assert (v>0).all() and (t>0).all()
    # ASE uses 3N in the logged instantaneous kinetic temperature.
    assert np.allclose(2*k/(8.617333262145e-5*t),3*800,rtol=2e-6)
    h=((u+k)*TO_MOL+v*PV*P0)/800
    hip=((u+k)*TO_MOL+v*PV*p)/800
    return h,hip,u*TO_MOL/800,t,p,v

def run(src):
    dst=OUT/src.name
    dst.mkdir(exist_ok=True)
    pilot=src/'UMT_pilot_CuNiZr_1566K.csv'
    plan={r['id']:r for r in read(pilot)}
    cfg=json.loads((src/'protocol.json').read_bytes())
    assert cfg['model_sha256']==MODEL and cfg['T_K']==1566 and cfg['p0_bar']==P0
    assert cfg['sample_every']==10 and cfg['dt_fs']==1
    slurm=(src/'slurm.txt').read_text().splitlines()
    slots={s[0]:s[1:] for s in (r.split('|') for r in slurm[1:slurm.index('SQUEUE')])}
    expected={'protocol_sha256':'protocol.json','source_sha256':'pilot.py','common_sha256':'common_md.py',
              'plan_sha256':pilot.name,'bench_sha256':'passed-cpu.json'}
    if (src/'qc'/'qc.json').is_file():
        std=json.loads((src/'qc'/'qc.json').read_bytes())
        standard={(r['state_id'],r['replica']):r for r in std['replicas']}
    else:standard={}
    replicas=[]
    traces=[]
    seeds=set()
    initials=set()
    thermo_hashes=set()
    for sid in refs+alloys:
        n=np.array([int(plan[sid]['N_'+e]) for e in E])
        assert n.sum()==800
        for rep in [1,2,3]:
            folder=src/'results'/sid/f'r{rep}'
            if not (folder/'done.json').exists():continue
            done=json.loads((folder/'done.json').read_bytes())
            assert done['status']=='completed' and done['step']==80000
            for fn in ['thermo.csv','meta.json']:
                assert done['hashes'][fn]==digest(folder/fn)
            meta=json.loads((folder/'meta.json').read_bytes())
            assert all(meta[k]==v for k,v in cfg.items())
            assert all(meta[k]==digest(src/file) for k,file in expected.items())
            assert [meta['counts'][e] for e in E]==n.tolist()
            assert (meta['state_id'],meta['replica'])==(sid,rep)
            assert meta['array_id']=='21570264' and done['job']==meta['job']
            slot=f"{meta['array_id']}_{meta['slot']}"
            if slots[slot][0]!='COMPLETED':
                print('Defer file that finished later than scheduler snapshot',slot)
                continue
            assert slots[slot][2]=='0:0'
            for pool,key in [(seeds,meta['seed']),(initials,meta['initial_sha256']),(thermo_hashes,done['hashes']['thermo.csv'])]:
                assert key not in pool
                pool.add(key)
            h,hip,u,t,p,v=thermo(folder/'thermo.csv')
            rho=n.dot(M)*1.66053906660/v
            row=dict(state=sid,rep=rep,seed=meta['seed'],job=meta['job'])
            for tag,x in [('H',h),('rho',rho),('T',t),('P',p)]:
                result=stats(x)
                for key in ['mean','sem30','half_delta','half_z']:
                    row[tag+'_'+key]=result[key]
                if tag=='H':
                    for key in ['sem15','sem50','equiv_samples','lag1_3ps']:
                        row[tag+'_'+key]=result[key]
                traces.append(dict(state=sid,rep=rep,quantity=tag,**result))
            row.update(H_instantP=hip.mean(),U_pot=u.mean(),p0V=PV*P0*v.mean()/800)
            if standard:
                qc=standard[sid,rep]
                assert qc['status']=='complete' and abs(qc['h']['mean']-row['H_mean'])<1e-9
                assert abs(qc['density_g_cm3']['mean']-row['rho_mean'])<1e-10
                row['H_qc_neff']=qc['h']['n_eff']
                row['H_qc_sem']=qc['h']['sem']
                row['qc_flags']='|'.join(qc['flags'])
            replicas.append(row)
    save(dst/'replicas.csv',replicas)
    save(dst/'block_check.csv',traces)
    print(slurm[0],len(replicas),'complete, checksums and energy calculations verified')
    print('Largest absolute half-difference statistic by quantity')
    for tag in ['H','rho','T','P']:
        row=max(replicas,key=lambda r:abs(r[tag+'_half_z']))
        print(tag,row['state'],row['rep'],row[tag+'_half_delta'],row[tag+'_half_z'])
    keys=['H_mean','H_half_delta','H_sem30','H_sem50','H_equiv_samples','T_mean','P_mean','rho_mean']
    for r in replicas:
        print(r['state'],r['rep'],*(round(r[k],4) for k in keys))
    # Identical number of complete preparations for every state. No partial trajectories.
    common=sorted(set.intersection(*[{r['rep'] for r in replicas if r['state']==sid} for sid in refs+alloys]))
    if len(common)<2:return
    states=[]
    for sid in refs+alloys:
        grouped=[r for r in replicas if r['state']==sid and r['rep'] in common]
        assert len(grouped)==len(common)
        data={k:np.array([r[k] for r in grouped]) for k in grouped[0] if k.startswith(('H','U_'))}
        state=dict(state=sid,n_starts=len(common),**{k:v.mean() for k,v in data.items() if k in ('H_mean','H_instantP','U_pot')})
        state['sem_starts']=data['H_mean'].std(ddof=1)/np.sqrt(len(common))
        for k in ['H_sem15','H_sem30','H_sem50']:state[k]=np.linalg.norm(data[k])/len(common)
        state['sem_sensitivity']=max(state[k] for k in ['H_sem15','H_sem30','H_sem50','sem_starts'])
        states.append(state)
    save(dst/'common_states.csv',states)
    x=np.array([[int(plan[sid]['N_'+e])/800 for e in E] for sid in alloys])
    w=np.concatenate((-x,np.eye(3)),axis=1)
    mixes=[dict(state=sid,complete_starts=','.join(map(str,common)),classification='diagnostic_only',
                exp_nominal=float(plan[sid]['H_exp_kJ_mol_atom'])) for sid in alloys]
    cov=[]
    for key in ['H_mean','H_instantP','U_pot','sem_starts','H_sem15','H_sem30','H_sem50','sem_sensitivity']:
        values=np.array([r[key] for r in states])
        if 'sem' in key:
            matrix=(w*values**2)@w.T
            mix=np.sqrt(np.diag(matrix))
            for sid,arr in zip(alloys,matrix):cov.append(dict(method=key,state=sid,**dict(zip(alloys,arr))))
        else:
            mix=w@values
        for r,val in zip(mixes,mix):r[key]=val
    for r in mixes:r['err_nominal']=r['H_mean']-r['exp_nominal']
    save(dst/'mixing_diagnostic.csv',mixes)
    save(dst/'covariance.csv',cov)
    for r in mixes:print(r['state'],r['H_mean'],r['sem_sensitivity'],r['err_nominal'])
    print('Diagnostic only. Confirm phase, stationarity and all starts before reporting.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot',type=Path)
    run(parser.parse_args().snapshot)
