"""Rebuild the audit from local copies. Run frames.py first."""
from frames import *
import re, gzip
import pandas as pd
from collections import defaultdict
from ase.io import read as atoms_read
from ase.data import atomic_numbers
def formula(s):
    return {e:float(v or 1) for e,v in re.findall(r'([A-Z][a-z]?)([\d.]*)',s.split('_')[0])}
def fractions(c):return {e:v/sum(c.values()) for e,v in c.items()}
def label(c):return ' '.join(f'{e}={n}' for e,n in c.items())
def mean(x):return float(np.mean(list(x)))
def ref(x,values,k):
    return sum(v*values[e][k] for e,v in x.items())
def mix(row,pure,x,fields):
    return {k:row[k]-ref(x,pure,k) for k in fields if row.get(k)!=None and all(pure[e].get(k)!=None for e in x)}
def lr(s):return s.relative_to(ROOT).as_posix()
def ascii_lines(p):return p.read_text(encoding='utf8',errors='replace').splitlines()
def summarized():
    info={};series=[];unc=[];windows=[];structure=[]
    for path in paths():
        obj=load(CACHE/(sha(path)+'.json'))
        d=obj['summary']; src=d['source']
        assert src==lr(path)
        info[src]=d
        series.append({**d,'counts':label(d['counts'])})
        for lst,k in [(unc,'unc'),(windows,'windows'),(structure,'order')]:
            lst.extend(dict(source=src,**x) for x in obj[k])
    save('phase_qc',series);save('pressure_volume',series)
    save('uncertainty',unc);save('windows',windows);save('structure',structure)
    return info
info=summarized()
cover=[];line=[];missing=[];replay=[];energy=[];cross=[];mixes={};replica_dispatch=[]
logs=defaultdict(list)
for f in sorted((M/'logs/slurm_out').glob('md_*.out')):
    lines=ascii_lines(f)
    for i,s in enumerate(lines):
        if '.traj' not in s or '/cache/' in s:continue
        match=re.search(r'(?:завершён, траектория|уже существует): .+?/stucture/(\S+\.traj)',s)
        if not match:continue
        block='\n'.join(lines[max(i-14,0):i])
        stamps=re.findall(r'T = ([\d.]+) K, P = ([\d.]+) bar',block)
        values=re.findall(r'(?:H|T) = (-?[\d.]+)', '\n'.join(lines[i+1:i+5]))
        logs[match[1]].append((f.name,i+1,stamps[-1] if stamps else None,values))
table=S/'chapter1/audit/ChapterComparison'
bin157=read(table/'input/archive157.csv')
ter427={r['key']:r for r in read(table/'results/archive427.csv')}
targets=read(OUT/'targets_A.csv')
md={(x['block'],x['key']):x for x in read(S/'CALPHAD/stage1/input/md.csv')}
temp={x['id']:x for x in read(F/'r04/source_checks.csv')}
checks=[];states={};summary_mix=[];meta={};deps=defaultdict(list)
cache={f.name.split('_melted')[0]:f for f in (M/'stucture/md_triple/cache').glob('*/*.traj')}
versions=defaultdict(list)
for p in [*M.glob('md_checkpoint*.json'),*(M/'checkpoints').glob('*.json')]:
    for k,v in load(p).items():
        versions[(k,v.get('final_enthalpy_kj_per_mol'))].append(p.name)
for b,suf in [('binary',''),('triple','_triple')]:
    cp=M/('md_checkpoint'+('_triple_full' if suf else '')+'.json')
    data=load(cp)
    cplines={json.loads(l[2:].split(': {')[0]):j for j,l in enumerate(ascii_lines(cp),1) if l.startswith('  "') and ': {' in l}
    full=load(M/f'enthalpy_full{suf}.json')
    init=load(M/f'enthalpy_data{suf}.json')
    records={i+'/'+j:d for i,a in full['systems'].items() for j,d in a['compounds'].items()}
    by_key={}
    if b=='binary':
        for row in bin157:
            candidate=[k for k,r in records.items() if r['enthalpy_mixing_kj_per_mol'] is not None and abs(r['enthalpy_mixing_kj_per_mol']-float(row['GRACE_rebuilt']))<1e-6]
            assert len(candidate)==1 and set(candidate[0].split('/')[0].split('-'))==set(row['pair'].split('-'))
            by_key[candidate[0]]=row
        assert len(by_key)==157
    else:by_key=ter427
    for t in [r for r in targets if r['block']==b]:
        key=t['key'];uid=b+'/'+key;form=t['form'];tf=int(t['T_file']); d=data[key];pure=t['label']=='pure'
        oldH=d['final_enthalpy_kj_per_mol'];T=d['final_temperature_K'];e=d['final_energy_ev_per_atom']
        assert md[b,key]['key']==key and all(float(t[k])==float(md[b,key][k])==v for k,v in [('H_record',oldH),('T_record',T),('frames',d['n_frames'])])
        record=records.get(key); chapter=by_key.get(key,{})
        ix=chapter.get('id',chapter.get('code',''))
        if t['archive_id']:assert ix==t['archive_id']
        nr=init['metadata']['generation_params']['total_atoms']
        count={form:nr} if pure else record['composition_counts']
        assert sum(count.values())==nr
        nom=formula(form); norm=fractions(nom)
        expected={j:round(nr*w) for j,w in list(norm.items())[:-1]}
        expected[list(norm)[-1]]=nr-sum(expected.values())
        path=d['output_traj'].split('/stucture/')[-1]
        f=M/'stucture'/path
        raw=info.get(lr(f)); tr=cache.get(form) if suf else None
        found=raw['counts'] if raw else {}
        melt={}
        if tr and tr.stat().st_size:
            with ulm.open(str(tr)) as a:melt=counts(a.numbers)
        if raw:assert found=={k:v for k,v in count.items() if v>0},uid
        if melt:assert melt=={k:v for k,v in count.items() if v>0},uid
        # get_temperature() with f=3N for unconstrained ASE files
        u=(e+1.5*kB*T)*EV
        pv=(u/EV-oldH/96.485)/6.242e-7
        locs=logs[path]
        matched=[z for z in locs if len(z[3])==2 and abs(float(z[3][0])-oldH)<.00501 and abs(float(z[3][1])-T)<.05001]
        logchoice=matched or locs
        stamps=[float(z[2][0]) for z in matched if z[2]]
        alg='md_engine.py:309-345,427-428' if not suf else ('md_engine_triple.py:289-331' if pure or key.startswith('Ni-Zr-Al/') else 'md_engine_triple_single.py:290-332,408-409')
        base=dict(series='A',id=uid,archive_id=ix,code=t['obs_code'],priority=t['priority'],part=form,T_file=tf,T_target=stamps[0] if stamps else None,T_appendix=chapter.get('T'),T_revised=1566 if t['label']=='CN29' else temp.get(ix,{}).get('T_source'),counts=label(count))
        ev=dict(**base,file=lr(f) if raw else None,sha=raw['sha'] if raw else None,source_trajectory='PROJECT_A/miedema_pipline/stucture/'+path,completion=d['completed_at'],checkpoint=f'{cp.name}:{cplines[key]}',versions='|'.join(versions[key,oldH]),function='md/'+alg,field='final_enthalpy_kj_per_mol | final_temperature_K | final_energy_ev_per_atom',basis='kJ/mol atom | K | eV/atom',log='|'.join(f'{q[0]}:{q[1]}' for q in logchoice),matched_output=len(matched),log_T_all=str(stamps),melt_cache=lr(tr) if tr else '',melt_counts=label(melt),production_counts=label(found),formula_sum=sum(nom.values()),generated=label(expected),round_match=count==expected,filename_T_ok=path.endswith('_'+str(tf)+'K.traj'))
        line.append(ev)
        z=dict(**base,E_eV_atom=e,T_record=T,H_record=oldH,U=u,E=e*EV,K=T*1.5*kB*EV,pV_inferred_bar_A3_atom=pv,H_inst_inferred=u+BAR*pv,correction_to_U=u-oldH)
        if raw:
            z.update({k:raw[k] for k in ['O','H','H_inst','PV','p','V','T','T_first','T_last','T_median','H_last','Hi_last','H_prod','O_no0','interaction']})
            z.update(dH=raw['O']-oldH,dT=raw['T']-T,dU=raw['U']-u,dE=raw['E']/EV-e,dpv=raw['pv_inst']-BAR*pv)
            z.update(H_no0=raw['H_no0'],O_last=raw['O_last'],frames=raw['frames'],first=raw['first'],last=raw['last'],N=raw['N'],sha=raw['sha'],source=raw['source'],ase=raw['ase'],dof=raw['dof'],p0=raw['p0'],phase_qc=raw['phase_qc'],pv_inst=raw['pv_inst'])
            assert abs(z['dH'])<1e-6 and abs(z['dT'])<1e-5 and abs(z['dU'])<1e-6,uid
        states[uid]=z;replay.append(z)
        meta[uid]=(t,record,count,chapter,raw,norm,ev)
        if ix in temp:checks.append(dict(**temp[ix],uid=uid,T_set_log=base['T_target'],log=ev['log'],T_record=T))
        if not pure:
            for j in count:deps[f'{b}/{j}/{j}_{tf}K'].append(uid)
    orig={i+'/'+j for i,a in init['systems'].items() for j in a['compounds']}
    for key in sorted(orig-records.keys()):missing.append(dict(series='A_generator',id=key,reason='empty cache in md_20117125.out:365,375 and inputs missing in md_20224075.out:106,109'))
for uid,z in states.items():
    t,d,count,chapter,raw,norm,ev=meta[uid];tf=z['T_file'];ix=z['archive_id'];b=t['block']
    invalid=bool(d and abs(ev['formula_sum']-1)>.00100001)
    keys={e:f'{b}/{e}/{e}_{tf}K' for e in count} if d else {}
    absent=[k for k in keys.values() if k not in states]
    suspects=[k for k in keys.values() if k in meta and meta[k][4] and meta[k][4]['phase_qc']=='suspect']
    phase=raw['phase_qc'] if raw else 'unknown'
    decision='reprocess' if raw else 'diagnostic_only'
    reason='external pressure and phase review' if raw else 'no production frames'
    if d and not ix:decision='exclude';reason+=' | outside appendix'
    if invalid or absent:decision='exclude';reason+=' | invalid sum or missing reference'
    if ix in temp:decision='rerun_needed';reason+=' | temperature conflict'
    if suspects or phase=='suspect':
        if decision!='exclude':decision='rerun_needed'
        reason+=' | structural alert'
    if d and ev['T_appendix'] and float(ev['T_appendix'])!=tf:
        reason+=' | appendix T differs'
    if t['label']=='CN29':reason+=' | revised T 1566 K'
    if not raw:missing.append(dict(series='A',id=uid,reason='need production coordinates, momenta, energies, cell, stress for H0, pressure and phase',path=ev['source_trajectory']))
    if not ev['matched_output']:missing.append(dict(series='A',id=uid,reason='no rounded H,T match in Slurm output'))
    for miss in absent:missing.append(dict(series='A',id=uid,reason='missing pure '+miss))
    cover.append(dict(series='A',id=uid,archive_id=ix,priority=t['priority'],provenance='frames+checkpoint' if raw else ('log+checkpoint' if ev['matched_output'] else 'checkpoint'),numeric_replay='frames' if raw else 'summary_U_conditional_3N',phase_qc=phase,uncertainty_status='one_start_blocks' if raw else 'unknown',decision=decision,reason=reason,frames_read=raw['frames'] if raw else 0,dependent_count=len(deps[uid]),refs='|'.join(keys.values()),suspect_refs='|'.join(suspects)))
    if not d or absent:continue
    pure={j:states[k] for j,k in keys.items()}
    x=fractions(count)
    a=mix(z,pure,x,['H_record','U','E','K','H','H_inst','PV','O','H_last','Hi_last','O_no0','H_prod','interaction'])
    a['old_cell']=a['H_record']
    old=z['H_record']-ref(norm,pure,'H_record') if b=='binary' else a['H_record']
    a['H_record']=old
    a['cell_minus_historical']=a['old_cell']-old
    assert abs(old-d['enthalpy_mixing_kj_per_mol'])<1e-6,uid
    reference=chapter.get('reference',d['delta_h_exp'])
    nominal=None if invalid else z['H_record']-ref(norm,pure,'H_record')
    a.update(closure_ext=a['H']-a['E']-a['K']-a['PV'] if 'H' in a else None,series='A',id=uid,archive_id=ix,code=t['obs_code'],T_file=tf,counts=label(count),decision=decision,old_reference=reference,
        T_appendix=chapter.get('T'),nominal_old=nominal,formula_sum=ev['formula_sum'],dH_saved=old-d['enthalpy_mixing_kj_per_mol'],H_table=chapter.get('GRACE'),residual_chapter=old-float(chapter['GRACE']) if chapter else None,rounding_bound=.005 if chapter else None,closure=a['U']-a['E']-a['K'],processing_to_U=a['U']-old,reference_correction=ref(norm if b=='binary' else x,pure,'H_record')-ref(x,pure,'U'),alloy_correction=z['U']-z['H_record'])
    mixes[uid]=a;energy.append(a)
save('temperature_checks',checks)

# Controls B. Retain each original set of endpoints.
detail={r['benchmark_id']:r for r in load(W/'results_analysis/detailed_results.json') if r['model']=='GRACE'}
bt=read(OUT/'targets_B.csv')
brows=[];stages=[];form=[];bstatic=[];brange=[]
for bid,case in detail.items():
    liquid=not bid.startswith('FORM')
    names=[r for r in bt if r['benchmark_id']==bid]
    pure={}; suspect=[]
    for row in names:
        j=row['part'];component=case['components'][j]
        folder=next(f for f in (B/bid).iterdir() if f.is_dir() and set(formula(f.name))==set(formula(j)))
        p=folder/('md_production.traj' if liquid else 'relaxation.traj')
        jf=p.with_suffix('.json') if liquid else folder/'calculation.json'
        result=load(jf)
        assert result['status']=='success' and result['steps']==int(row['steps'])
        item=dict(series='B',id=bid+'/'+j,benchmark_id=bid,part=j,T_target=row['T_to_check'],file=lr(p),sha=sha(p))
        for stage in folder.glob('*.json'):
            a=load(stage)
            stages.append(dict(id=item['id'],stage=stage.stem,**{k:a.get(k) for k in ['started_at','finished_at','elapsed_time','status','steps']}))
        if liquid:
            raw=info[lr(p)]
            assert len({raw['frames'],int(row['frames']),301})==1 and result['steps']==30000
            err=raw['O']-float(row['stored_H_kJ_mol'])
            assert abs(err)<1e-6 and abs(raw['E']/EV-float(row['stored_Epot_eV_atom']))<1e-8
            assert abs(raw['O']-component['avg_enthalpy_kJ_per_mol'])<1e-6
            num=raw['counts'];phase=raw['phase_qc']
            if phase=='suspect':suspect.append(j)
            rec=dict(**item,**{k:v for k,v in raw.items() if k not in ('sha','counts')},counts=label(num),H_record=component['avg_enthalpy_kJ_per_mol'],dH=err)
            replay.append(rec);brows.append(rec)
            with ulm.open(str(folder/'md_equilibration.traj')) as a,ulm.open(str(p)) as ab:
                rec['same_parent_cell']=np.allclose(a.cell,ab.cell)
                rec['same_parent_pos_PBC']=np.max(abs(((a.positions-ab.positions)@np.linalg.inv(a.cell)+.5)%1-.5))<1.e-6
                rec['equil_hash']=sha(folder/'md_equilibration.traj')
        else:
            at=atoms_read(p,index=-1,format='traj')
            num=counts(at.numbers);phase='static'
            raw=dict(E=at.get_potential_energy()/len(at))
            assert abs(raw['E']-component['energy_eV_per_atom'])<1.e-6
            bstatic.append(dict(**item,counts=label(num),E_eV_atom=raw['E'],force_max_eV_A=np.linalg.norm(at.get_forces(),axis=1).max(),stress_max_GPa=abs(at.get_stress()/GPa).max(),steps=result['steps'],elapsed=result['elapsed_time']))
        if j==case['composition']:alloy=raw;cell=fractions(num);cell_count=num
        else:pure[j]=raw
        line.append(dict(**item,counts=label(num),log=lr(jf),function='collect_results.py:101-125,319-348' if liquid else 'collect_results.py:298-317',field='avg_enthalpy_kJ_per_mol' if liquid else 'energy_eV_per_atom',basis='kJ/mol atom' if liquid else 'eV/atom'))
        cover.append(dict(series='B',id=item['id'],provenance='frames+json',numeric_replay='frames',phase_qc=phase,uncertainty_status='one_start_blocks' if liquid else 'convergence_check',decision='reprocess' if liquid else 'diagnostic_only',frames_read=301 if liquid else 1,reason='individual references' if liquid else '0 K control'))
    nom=fractions(formula(case['composition']))
    if liquid:
        for z in cover[-len(names):]:
            if suspect and (z['phase_qc']=='suspect' or z['id'].endswith('/'+case['composition'])):z.update(decision='rerun_needed',reason='ordered Zr phase')
        a=mix(alloy,pure,cell,['H','O','E','K','PV','U','H_inst','H_prod','H_last','Hi_last','O_no0','interaction'])
        original=mix(alloy,pure,nom,['O','H','E','K','pv_inst'])
        val=original['O']
        assert abs(original['E']-float(row['reconstructed_delta_Epot']))<1e-6,(bid,original['E'],row['reconstructed_delta_Epot'])
        energy.append(dict(series='B',id=bid,H_record=val,old_cell=a['O'],nominal_E_full=original['E'],nominal_E=original['E']*96.485/EV,nominal_K=original['K']*96.485/EV,nominal_minus_pV=-original['pv_inst']*96.485*6.242e-7/BAR,nominal_external=original['H'],cell_minus_historical=a['O']-val,processing_to_U=a['U']-val,closure=a['H']-a['E']-a['K']-a['PV'],counts=label(cell_count),T_file=row['T_to_check'],decision='rerun_needed' if suspect else 'reprocess',old_reference=case['experimental_value_kJ_per_mol_atom'],**a))
    else:
        val=mix(alloy,pure,nom,['E'])['E']*96.485
        form.append(dict(id=bid,formula=case['composition'],counts=label(cell_count),formation=val,formation_cell=mix(alloy,pure,cell,['E'])['E']*EV,experiment=case['experimental_value_kJ_per_mol_atom']))
    assert abs(val-case['calculated_value_kJ_per_mol_atom'])<1e-6 and abs(val-float(row['reported_result_kJ_mol_atom']))<1e-6,bid
assert len(cover)==862+len(bt)
save('coverage',cover);save('missing',missing);save('lineage',line);save('replay_old',replay);save('energy_terms',energy)
save('B_stages',stages);save('B_static',bstatic);save('B_components',brows)
for (j,tf),g in pd.DataFrame(brows).groupby(['part','T_target']):
    if len(g)>1 and len(formula(j))==1:
        brange.append(dict(element=j,T=tf,n=len(g),starts=g.pos_start_hash.nunique(),equil_parents=g.equil_hash.nunique(),trajectories=g.sha.nunique(),runs=' '.join(g.benchmark_id),**{'range_'+k:np.ptp(g[k].to_numpy()) for k in ['O','E','K','pv_inst','H','p','T']}))
save('B_ranges',brange)
# Structural energies A
rel=[];pureA={}; records=load(M/'systems_data.json')['systems']
for file in sorted((M/'relax_structure').glob('*/*/*_metadata.json')):
    r=load(file);p=file.parent/Path(r['relaxed_structure']).name
    at=atoms_read(p,format='vasp')
    c=counts(at.numbers);e=r['final_energy_eV_per_atom']
    assert len(at)==r['n_atoms'] and abs(r['total_energy_eV']/len(at)-e)<1e-7
    system=file.parent.parent.name
    if system=='pure':pureA[r['name']]=e
    a=records.get(system,{}).get('compounds',{}).get(r['name'],{})
    rel.append(dict(file=lr(p),system=system,name=r['name'],counts=label(c),volume=at.get_volume()/len(at),cell=str(at.cell.tolist()),N=len(at),E=e,elapsed=r['relax_time_seconds'],mp_id=a.get('material_id'),hull=a.get('energy_above_hull'),experiment=a.get('delta_h_exp'),cell_fraction=fractions(c),force_stress='unavailable',steps_limit=r['steps']))
for r in rel:
    x=r.pop('cell_fraction')
    if set(x)<=set(pureA):r['formation_0K']=EV*(r['E']-sum(pureA[e]*v for e,v in x.items()))
    for a in form:
        y=fractions(formula(a['formula']))
        if x.keys()==y.keys() and all(abs(y[j]-x[j])<1e-6 for j in x):
            a.update(archive_A=r.get('formation_0K'),A_structure=r['file'],A_mp_id=r['mp_id'])
save('intermetallics',rel);save('FORM8',form)
print('archive A and controls B',len(cover),len(rel),flush=True)
