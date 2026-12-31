"""Independent completion check for the immutable 1566 K pilot. No network or Slurm."""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

DST=Path(__file__).resolve().parent
ROOT=DST.parent.parent
SNAP='20261231T054227Z'
SRC=ROOT/'umt'/'snapshots'/SNAP
BLOCK=ROOT/'umt'/'partial_review'/SNAP
TRAJ=ROOT/'umt'/'completed'/'21570264'/'results'
ELEMENTS=['Cu','Ni','Zr']
REFS=[f'REF-{s}-1566' for s in ELEMENTS]
MIX=['657','671','685']
KJ=1.602176634e-19*6.02214076e23/1000
P0_TERM=101325*1e-30*6.02214076e23/1000

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def post(name,rows):
    with (DST/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.11g') if isinstance(v,(float,np.floating)) else v for k,v in r.items()})

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def direct_measures(folder):
    data=np.loadtxt(folder/'thermo.csv',delimiter=',',skiprows=1,usecols=[0,2,3,4,5,6])
    assert np.array_equal(data[:,0],np.arange(0,80001,10))
    assert data.shape==(8001,6) and np.isfinite(data).all()
    step,t,p,v,u,k=data[-3000:].T
    assert (step[0],step[-1])==(50010,80000)
    h=((u+k)*KJ+v*P0_TERM)/800
    return h,t,p,v

def verify():
    qc=json.loads((SRC/'qc'/'qc.json').read_bytes())
    assert not qc['errors'] and len(qc['replicas'])==18 and len(qc['mixtures'])==3
    assert all(r['status']=='complete' and not r['flags'] for r in qc['replicas'])
    assert all(not m['flags'] for m in qc['mixtures'])
    assert qc['covariance_order']==MIX
    plan=read(SRC/'UMT_pilot_CuNiZr_1566K.csv')
    assert [p['id'] for p in plan]==REFS+MIX
    counts=np.array([[int(p['N_'+e]) for e in ELEMENTS] for p in plan])
    assert (counts.sum(axis=1)==800).all() and np.array_equal(counts[:3],800*np.eye(3))
    x=counts[3:]/800
    w=np.c_[-x,np.eye(3)]
    h=np.zeros((6,3,3000))
    quality=[]
    for i,sid in enumerate(REFS+MIX):
        for k in range(3):
            sub=Path(sid)/('r'+str(k+1))
            folder=SRC/'results'/sub
            destination=TRAJ/sub
            done=json.loads((folder/'done.json').read_bytes())
            meta=json.loads((folder/'meta.json').read_bytes())
            assert done['status']=='completed' and done['step']==80000
            assert (meta['state_id'],meta['replica'],meta['T_K'],meta['p0_bar'])==(sid,k+1,1566,1.01325)
            assert [meta['counts'][e] for e in ELEMENTS]==list(counts[i])
            for file,check in done['hashes'].items():
                assert digest(destination/file)==check
                if file in ['thermo.csv','meta.json']:assert digest(folder/file)==check
            assert digest(destination/'initial.npz')==meta['initial_sha256']
            h[i,k],t,p,v=direct_measures(folder)
            with np.load(destination/'frames.npz') as frames,np.load(destination/'final.npz') as last:
                assert np.array_equal(frames['step'],np.arange(0,80001,100))
                assert np.allclose(np.linalg.det(frames['cell'][-300:]),v[9::10],atol=1e-7,rtol=1e-10)
                assert np.allclose(frames['frac'][-1]@frames['cell'][-1],last['pos'],atol=1e-6)
                assert np.array_equal(frames['Z'],last['Z'])
            phase=json.loads((destination/'phase.json').read_bytes())['replicas'][0]
            assert not phase['warnings'] and phase['full_history'] and phase['sha256']==done['hashes']['frames.npz']
            prod=phase['windows']['production']
            first=phase['windows']['prod_first']
            last=phase['windows']['prod_last']
            hottest=phase['windows']['melt_tail']
            mode=max(prod['mean_power'],key=prod['mean_power'].get,default=None)
            quality.append(dict(state=sid,rep=k+1,H=h[i,k].mean(),T_K=t.mean(),p_bar=p.mean(),
                H_delta_15ps=h[i,k,1500:].mean()-h[i,k,:1500].mean(),
                MSD10_A2=prod['msd']['10ps']['all_A2'],MSD5_first10_A2=first['msd']['5ps']['all_A2'],
                MSD5_last10_A2=last['msd']['5ps']['all_A2'],q6_cluster_max=prod['max_cluster'],
                strongest=mode,power_3200=hottest['mean_power'].get(mode),power_1566=prod['mean_power'].get(mode),
                power_early=first['mean_power'].get(mode),power_late=last['mean_power'].get(mode)))
    post('trajectory_check',quality)
    # Verify chapter outputs against direct calculations and against both uncertainty diagnostics.
    dh=w@h.mean(axis=(1,2))
    assert np.allclose(dh,[m['dH'] for m in qc['mixtures']],rtol=0,atol=1e-10)
    fixed=read(BLOCK/'mixing_diagnostic.csv')
    assert [r['state'] for r in fixed]==MIX
    assert np.allclose(dh,[float(r['H_mean']) for r in fixed],rtol=0,atol=1e-7)
    est=np.array([qc['states'][key]['sem'] for key in REFS+MIX])
    sigma=(w*est**2)@w.T
    assert np.allclose(sigma,qc['covariance']['sem'],rtol=0,atol=1e-12)
    assert np.all(np.linalg.eigvalsh(sigma)>0)
    sem=np.sqrt(np.diag(sigma))
    ref=(x*est[:3]**2)@x.T
    corr=sigma/np.outer(sem,sem)
    post('covariance',[dict(method=method,state=key,**dict(zip(MIX,vals))) for method,matrix in
         [('C_shared_references',ref),('C_total',sigma),('correlation',corr)]
         for key,vals in zip(MIX,matrix)])
    post('contrast',[dict(state_a=MIX[i],state_b=MIX[j],dH_b_minus_a=dh[j]-dh[i],
        se_difference=np.sqrt(sigma[i,i]+sigma[j,j]-2*sigma[i,j]),se_assuming_independent=np.hypot(sem[i],sem[j]))
        for i,j in itertools.combinations(range(3),2)])
    # Exhaustive sensitivity to removing one independent start per state.
    means=h.mean(axis=2)
    assert np.allclose(means.mean(axis=1),[qc['states'][i]['mean'] for i in REFS+MIX],atol=1e-9,rtol=0)
    deltas=np.array([w@((means.sum(axis=1)-means[np.arange(6),drop])/2)
                     for drop in itertools.product(range(3),repeat=6)])
    assert deltas.shape==(729,3) and np.allclose(deltas.mean(axis=0),dh,atol=1e-11,rtol=0)
    # Independent deletion within one state at a time, retaining all other 3-start means.
    influence=[]
    for i,sid in enumerate(REFS+MIX):
        for k in range(3):
            d=w[:,i]*(means[i].mean()-means[i,k])/2
            influence.append(dict(state_removed=sid,rep_removed=k+1,**dict(zip(MIX,d))))
    post('influence',influence)
    halves=np.stack([w@part.mean(axis=(1,2)) for part in np.split(h,2,axis=2)])
    thirds=np.stack([w@part.mean(axis=(1,2)) for part in np.split(h,3,axis=2)])
    # Long blocks (10 and 15 ps) probe low-frequency sensitivity at the cost of very few blocks.
    long=[]
    for duration in [1.5,3.,5.,10.,15.]:
        b=h.reshape((6,3,-1,int(duration*100))).mean(axis=-1)
        n=b.shape[-1]
        se=np.sqrt(b.var(axis=-1,ddof=1).sum(axis=1)/n)/3
        c=(w*se**2)@w.T
        long.append(dict(block_ps=duration,n_blocks_per_start=n,**dict(zip(MIX,np.sqrt(np.diagonal(c))))))
    post('long_blocks',long)
    sensitivity=[dict(state=sid,full=dh[i],first15=halves[0,i],last15=halves[1,i],
                 shift15=halves[1,i]-halves[0,i],first10=thirds[0,i],middle10=thirds[1,i],
                 last10=thirds[2,i],drop_one_per_state_min=deltas[:,i].min(),
                 drop_one_per_state_max=deltas[:,i].max(),max_abs_shift=np.abs(deltas[:,i]-dh[i]).max(),
                 sem_QC=sem[i],sem_fixed=float(fixed[i]['sem_sensitivity']),
                 sem_shared=np.sqrt(ref[i,i]),share_variance_common=ref[i,i]/sigma[i,i])
                 for i,sid in enumerate(MIX)]
    post('sensitivity',sensitivity)
    baseline=[r for r in read(ROOT/'audit/Miedema/results/pilot_compared.csv') if r['coord']=='cell800']
    assert [r['id'] for r in baseline]==MIX and np.allclose(x,[[float(r[e]) for e in ELEMENTS] for r in baseline])
    comparison=[]
    for i,r in enumerate(baseline):
        assert r['T_K']=='1566' and float(r['H_exp_nominal'])==float(plan[i+3]['H_exp_kJ_mol_atom'])
        entry=dict(id=MIX[i],code=r['code'],T_K=1566,N_Cu=counts[i+3,0],N_Ni=counts[i+3,1],N_Zr=counts[i+3,2],
              H_exp_nominal=float(r['H_exp_nominal']),Miedema_chapter=float(r['M_chapter']),
              CALPHAD_A=float(r['CALPHAD_A']),Deffrennes_RK=float(r['RK']),GRACE=dh[i],SEM_GRACE=sem[i],
              GRACE_minus_exp=dh[i]-float(r['H_exp_nominal']),GRACE_minus_A=dh[i]-float(r['CALPHAD_A']))
        comparison.append(entry)
    post('chapter',comparison)
    stats=[]
    for method in ['Miedema_chapter','CALPHAD_A','Deffrennes_RK','GRACE']:
        err=np.array([r[method]-r['H_exp_nominal'] for r in comparison])
        stats.append(dict(method=method,n=3,MAE=np.abs(err).mean(),bias=err.mean(),RMSE=np.sqrt(np.mean(err**2))))
    post('metrics',stats)
    # Propagate only the existing shared-reference uncertainty to the other 26 points.
    full=read(ROOT/'CuNiZr_29_CALPHAD.csv')
    assert len({(r['N_Cu'],r['N_Ni'],r['N_Zr']) for r in full})==len(full)==29
    fractions=np.array([[int(r['N_'+e])/800 for e in ELEMENTS] for r in full])
    assert np.allclose(fractions.sum(axis=1),1)
    shared=(fractions*est[:3]**2)@fractions.T
    ids=[r['idx'] for r in full]
    assert len(set(ids)-set(MIX))==26 and [r['idx'] for r in full if r['pilot_candidate']=='yes']==MIX
    post('shared29',[dict(id=ids[i],code=r['code'],pilot=r['pilot_candidate'],
          sem_reference_only=np.sqrt(shared[i,i]),**dict(zip(ids,shared[i]))) for i,r in enumerate(full)])
    dispatch=read(SRC/'dispatch.csv')
    assert len(dispatch)==18 and all(d['slurm']=='COMPLETED' and d['exit_code']=='0:0' for d in dispatch)
    elapsed=lambda d:sum(float(q)*k for q,k in zip(d['elapsed'].split(':'),(3600,60,1)))/3600
    budgets=[]
    for name,group in [('all',dispatch),('alloys',[d for d in dispatch if d['state'] in MIX])]:
        times=np.array([elapsed(d) for d in group])
        budgets.append(dict(sample=name,n=len(times),hours_low=times.min(),hours_high=times.max(),
          hours_mean=times.mean(),cpu_hours_used=8*times.sum(),cpu_hours_78=78*8*times.mean(),
          wall_hours_78_ideal_at_6=78*times.mean()/6))
    post('resources',budgets)
    print('Verified 18 completed runs, 3 alloys and 3 references. New distinct cells:',len(full)-3)
    print('GRACE',dh,'SEM',sem,'omission max',np.max(abs(deltas-dh),axis=0))
    print('Common-reference term across 29',np.sqrt(np.diag(shared)).min(),np.sqrt(np.diag(shared)).max())

if __name__=='__main__':
    verify()
