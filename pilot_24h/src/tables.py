"""Export aggregate scientific results for the MD stage, without paths or raw trajectories."""
import csv,io,json
from pathlib import Path
import numpy as np
def read(path):
    path=Path(path)
    return json.loads(path.read_text(encoding='utf-8')) if path.exists() else {}
def csvout(path,rows):
    if not rows:return
    cols=list(dict.fromkeys(key for row in rows for key in row))
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=cols,lineterminator='\n')
    w.writeheader();w.writerows(rows)
    tmp=path.with_suffix('.part.csv')
    tmp.write_text(out.getvalue(),encoding='utf-8',newline='')
    tmp.replace(path)
def nve_metrics(root,dt,system,blocks):
    d=root/('dt'+dt)
    info=read(d/'timing.json')
    if not info:return None
    keys=['t_fs','e_total','T','rmin','fmax','p_GPa']
    parts=[]
    for file in sorted(d.glob('chunk_*.npz')):
        with np.load(file) as f:
            parts.append({k:f[k] for k in keys})
    t,E,T,r,F,p=[np.concatenate([x[k] for x in parts]) for k in keys]
    assert len(t)==info['steps']+1 and t[0]==0 and t[-1]==5000 and np.all(np.diff(t)==float(dt))
    drift=float(np.polyfit(t/5000,E/400,1)[0]*1000)
    assert abs(drift-info['drift_linear_meV_atom'])<1e-7
    therm=t%10==0
    assert np.all(np.isfinite(p[therm])) and np.all(np.isfinite(E+T+r+F))
    rel=abs(drift)/1000/(8.617333262145e-5*T.mean())
    for i in range(100):
        sel=(t>i*50)&(t<=(i+1)*50)
        de=(E[sel]-E[0])*1000/400
        blocks.append(dict(system=system,dt_fs=dt,center_ps=(i+.5)*.05,mean_dE_meV_atom=de.mean(),
                           min_dE_meV_atom=de.min(),max_dE_meV_atom=de.max(),mean_T_K=T[sel].mean()))
    rec=dict(system=system,dt_fs=dt,N=400,frames=len(t),duration_ps=5,T_mean_K=T.mean(),
             pressure_mean_GPa=p[therm].mean(),drift_meV_atom=drift,abs_drift_kBT=rel,drift_ok=rel<.01,
             F_max_eV_A=F.max(),r_min_A=r.min(),restart_pos_A=info['restart']['xyz_A'],
             restart_p_ASE=info['restart']['momentum_ase'],restart_ok=info['restart']['passed'],
             steps_s=info['rate_sps'],wall_s=info['wall_s'])
    return rec
def export():
    cfg=read('configs/pilot.json')
    R=Path('results')
    runs=[];nves=[];qc=[];speeds=[];profiles=[];blocks=[]
    for system in cfg['systems']:
        nve=read(R/f'nve_{system}/summary.json')
        for phase in ('nve','speed','screen'):
            root=Path('runs')/phase/system
            m=read(root/'manifest.json')
            if not m: continue
            it=m['run_id']; assert m['weights_sha256']==cfg['weights_sha256']
            x=system[:2]
            if phase=='nve': counts=(220,120,60)
            else:counts=cfg['systems'][system][:3]
            base=dict(parent=it,system=system,split=phase,origin=m['origin'],model=m['model'],hyff=m['hyff'],
               weights_sha256=m['weights_sha256'],precision=m['precision'],N=m['N'],Zr=counts[0],Ni=counts[1] if x=='Ni' else 0,
               Cu=counts[1] if x=='Cu' else 0,Al=counts[2],**{'seed_'+k:v for k,v in m['seeds'].items()})
            if phase=='nve':
                for dt in ('1.0','0.5'):
                    r=nve_metrics(root,dt,system,blocks)
                    if not r:continue
                    r['pair_status']=nve.get('status','pending')
                    r['spectra_pass']=nve.get('comparison',{}).get('spectra_pass')
                    nves.append(r)
                    runs.append(dict(**base,stage='dt'+dt,mode='NVE',target_K=2300,mean_T_K=r['T_mean_K'],
                              v_A3=m['initial_v_A3'],dt_fs=dt,save_fs=dt,duration_ps=5.,steps=r['frames']-1,
                              wall_s=r['wall_s'],steps_s=r['steps_s'],status='recorded' if r['restart_ok'] else 'review',
                              reason='paired NVE '+r['pair_status']))
            for stfile in sorted(root.glob('*/stats.json')):
                st=read(stfile)
                obs=st['stage'].startswith('observe')
                window=read(R/f"{system}_{st['T_target']}/qc.json") if obs else {}
                runs.append(dict(**base,stage=st['stage'],mode=st['mode'],target_K=st['T_target'],
                          mean_T_K=st['mean_T_K'],v_A3=st['mean_v_A3'],dt_fs=st['dt_fs'],
                          save_fs=('1 through 10 ps then 5' if obs or phase=='speed' and st['mode']=='NVT' else '10') if st['write'] else 'off',
                          duration_ps=st['duration_ps'],steps=st['steps'],wall_s=st['seconds'],steps_s=st['warm_rate'],
                          status=window.get('status','recorded'),reason=';'.join(window.get('flags',[])) if obs else 'timing' if phase=='speed' else 'preparation'))
        sp=read(R/f'speed_{system}.json')
        if sp:
            for e in ['NPT','NVT']:
                a=sp[e];speeds.append(dict(system=system,mode=e,N=1000,dt_fs=a['tests'][0]['dt_fs'],
                    plain_sps=a['sps_plain'],io_sps=a['sps_io'],elapsed_change_pct=100*(a['sps_plain']/a['sps_io']-1),
                    restart_ok=a['restart']['passed'],restart_x_A=a['restart']['xyz_A'],restart_cell_A=a['restart']['cell_A'],
                    restart_p_ASE=a['restart']['momentum_ase']))
        for T in (1300,1600):
            dest=R/f'{system}_{T}'
            v=read(dest/'qc.json')
            if not v:continue
            therm=read(dest/'thermo_blocks.json')
            fast=read(dest/'fast_qc.json')
            assert v['origin']=='real_md' and v['system']==system and v['T_target']==T
            row=dict(window=dest.name,parent=cfg['run']+'_screen_'+system,system=system,target_K=T,
                T_K=v['T_K'],p_GPa=v['p_GPa'],rho_g_cm3=v['density_g_cm3'],npt_rho_g_cm3=v['density_npt'],
                blocks_descriptive=9,delta_U_meV_atom=1000*therm['NVT']['U_eV_atom']['delta'],
                delta_p_GPa=therm['NVT']['p_GPa']['delta'],delta_npt_v_A3=therm['NPT']['v_A3']['delta'],
                max_cluster=v['largest_cluster_max'],Q6_fraction=v['q6_fraction_mean'],ico_fraction=v['ico_fraction_mean'],
                duration_ps=v['duration_ps'],last_lag_ps=v['last_lag_ps'],q_Ainv=v['q_peak_Ainv'] if v['q_resolved'] else None,
                tau_v_proxy_fs=fast.get('tau_v_fs'),tau_v_status=fast.get('status'),status=v['status'],flags=';'.join(v['flags']),
                thermo_shifts=';'.join(v['thermo_shifts']),structural_shifts=';'.join(v['structural_shifts']))
            for el,val in v['species'].items():
                for key in ['tau_alpha_ps','tau_status','tau_lower_bound_ps','cn_mean','msd_last_A2']:
                    row[el+'_'+key]=val[key]
                for key,value in v['D_diag'].get(el,{}).items():row[el+'_'+key]=value
            qc.append(row)
            with (dest/'dynamics.csv').open(encoding='utf-8') as stream:
                profiles.extend(dict(window=dest.name,**r) for r in csv.DictReader(stream))
    for name,rows in [('runs',runs),('nve',nves),('nve_blocks',blocks),('speed',speeds),('qc',qc),('dynamics',profiles)]:
        csvout(R/(name+'.csv'),rows)
    return dict(nve=len(nves),timing=len(speeds),completed_segments=len(runs),windows=len(qc))
if __name__=='__main__':print(export())
